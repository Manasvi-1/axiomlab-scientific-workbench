"""Original exact-arithmetic implementation. No BootLoops code is imported.

Input strings preserve decimal/rational values exactly. Verification labels
are scoped to the supported operation; they never certify arbitrary science.
"""
from dataclasses import dataclass
from fractions import Fraction as F
import hashlib
import json
import re


class InputError(ValueError):
    pass


class MissingInput(InputError):
    pass


class ProvenanceError(InputError):
    pass


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def required(obj, name):
    if name not in obj:
        raise MissingInput(f"Required field missing: {name}")
    return obj[name]


def rational(value):
    if isinstance(value, bool) or not isinstance(value, (str, int)):
        raise InputError("Use integers or quoted decimals/fractions, never floating-point JSON numbers.")
    s = str(value)
    if len(s) > 64 or not re.fullmatch(r"[+-]?(?:\d+(?:/\d+)?|\d+(?:\.\d*)?(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?)", s):
        raise InputError("Invalid or oversized rational value (maximum 64 characters).")
    exponent = re.search(r"[eE]([+-]?\d+)$", s)
    if exponent and abs(int(exponent[1])) > 100:
        raise InputError("Decimal exponent must be within -100..100.")
    try:
        v = F(s)
    except (ValueError, ZeroDivisionError) as exc:
        raise InputError("Invalid rational value or zero denominator.") from exc
    if max(v.numerator.bit_length(), v.denominator.bit_length()) > 512:
        raise InputError("Rational value exceeds the 512-bit input limit.")
    return v


@dataclass(frozen=True)
class Q:
    """Complex number with exact rational components."""
    re: F = F(0)
    im: F = F(0)

    def __add__(self, other):
        other = lift(other)
        return Q(self.re + other.re, self.im + other.im)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.re, -self.im)

    def __sub__(self, other):
        return self + -lift(other)

    def __mul__(self, other):
        other = lift(other)
        return Q(self.re*other.re-self.im*other.im, self.re*other.im+self.im*other.re)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = lift(other)
        d = other.re**2 + other.im**2
        if not d:
            raise ZeroDivisionError("zero complex divisor")
        return Q((self.re*other.re+self.im*other.im)/d,
                 (self.im*other.re-self.re*other.im)/d)

    def __bool__(self):
        return bool(self.re or self.im)

    def json(self):
        return {"re": str(self.re), "im": str(self.im)}


def lift(value):
    return value if isinstance(value, Q) else Q(F(value))


def number(value):
    if isinstance(value, dict):
        if set(value) != {"re", "im"}:
            raise InputError("Complex values require exactly re and im fields.")
        return Q(rational(value["re"]), rational(value["im"]))
    return Q(rational(value))


def vector(value, minimum=1, maximum=13):
    if not isinstance(value, list) or not minimum <= len(value) <= maximum:
        raise InputError(f"Expected an array with {minimum}..{maximum} values.")
    return [number(v) for v in value]


def horner(coeffs, x):
    value = Q()
    for c in reversed(coeffs):
        value = value*x+c
    return value


def direct_polynomial(coeffs, x):
    # Deliberately distinct evaluation route from Horner.
    return Q(sum((c.re*x**i for i,c in enumerate(coeffs)), F(0)),
             sum((c.im*x**i for i,c in enumerate(coeffs)), F(0)))


def eliminate(matrix, rhs):
    n = len(rhs)
    rows = [list(row)+[rhs[i]] for i,row in enumerate(matrix)]
    for col in range(n):
        pivot = next((k for k in range(col,n) if rows[k][col]), None)
        if pivot is None:
            raise InputError("Singular system: a unique solution is required.")
        rows[col], rows[pivot] = rows[pivot], rows[col]
        scale = rows[col][col]
        rows[col] = [v/scale for v in rows[col]]
        for k in range(n):
            if k != col:
                scale = rows[k][col]
                rows[k] = [a-scale*b for a,b in zip(rows[k],rows[col])]
    return [row[-1] for row in rows]


def determinant(matrix):
    """Laplace expansion: slow but structurally distinct from elimination (n<=6)."""
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((matrix[0][j]*((-1)**j)*determinant([
        row[:j]+row[j+1:] for row in matrix[1:]]) for j in range(len(matrix))), Q())


def check(label, passed, detail):
    return {"name":label, "passed":bool(passed), "detail":detail}


def enforce_provenance(train, heldout, parents):
    """Validate asserted data lineage. Cannot authenticate externally supplied history."""
    if not isinstance(parents, dict) or len(parents) > 100:
        raise ProvenanceError("parents must be a mapping with at most 100 nodes.")
    def valid_id(v):
        return isinstance(v,str) and bool(re.fullmatch(r"[A-Za-z0-9_.:-]{1,64}",v))
    nodes = set(train+heldout)
    for key, values in parents.items():
        if not valid_id(key) or not isinstance(values,list) or len(values)>20 or not all(valid_id(v) for v in values):
            raise ProvenanceError("Invalid provenance node or parent list.")
        nodes.update([key,*values])
    if not all(valid_id(v) for v in nodes) or len(nodes)>200:
        raise ProvenanceError("Invalid or oversized provenance graph.")
    memo={}
    def ancestors(node, trail):
        if node in trail:
            raise ProvenanceError("Provenance graph contains a cycle.")
        if node in memo:
            return memo[node]
        seen={node}
        for p in parents.get(node,[]):
            seen |= ancestors(p, trail|{node})
        memo[node]=seen
        return seen
    for node in nodes:
        ancestors(node,set())
    fit=set().union(*(memo[n] for n in train))
    verify=set().union(*(memo[n] for n in heldout))
    if fit & verify:
        raise ProvenanceError("Fit and check data share declared ancestry: "+", ".join(sorted(fit&verify)))
    return {"fit_sources":train, "check_sources":heldout, "parents":parents,
            "declared_ancestry_disjoint":True,
            "limit":"User-supplied lineage is checked for consistency, not independently authenticated."}


def integrate(spec):
    coeffs=vector(required(spec,"coefficients"))
    a,b=rational(required(spec,"lower")),rational(required(spec,"upper"))
    analytic=sum((c*((b**(i+1)-a**(i+1))/F(i+1)) for i,c in enumerate(coeffs)),Q())
    # Interpolatory quadrature on rational nodes. Both routes share the
    # monomial integral identity and Fraction arithmetic; do not claim total independence.
    n=len(coeffs)
    if a==b:
        quadrature=Q()
    else:
        nodes=[a+(b-a)*F(j,max(1,n-1)) for j in range(n)]
        moments=[Q((b**(k+1)-a**(k+1))/F(k+1)) for k in range(n)]
        weights=eliminate([[Q(x**k) for x in nodes] for k in range(n)],moments)
        quadrature=sum((w*direct_polynomial(coeffs,x) for w,x in zip(weights,nodes)),Q())
    checks=[check("antiderivative_vs_quadrature", analytic==quadrature,
                  "Exact rational complex equality; shared Fraction arithmetic and monomial moments.")]
    candidate=number(spec["candidate"]) if "candidate" in spec else analytic
    delta=candidate-quadrature
    checks += [check("real_component",delta.re==0,str(delta.re)),
               check("imaginary_component",delta.im==0,str(delta.im)),
               check("negative_control",(analytic+Q(F(1)))!=quadrature,"Adding 1 to the candidate is rejected.")]
    return {"value":analytic.json(),"cross_check":quadrature.json(),"candidate":candidate.json()},checks,{
        "claim":"Exact definite integral of the supplied polynomial over rational real bounds.",
        "routes":["coefficient antiderivative","interpolatory rational quadrature"],
        "shared":["Fraction arithmetic","polynomial monomial moments"],
        "limits":["Not a general-purpose integrator; no transcendental integrands."]}


def solve(spec):
    raw=required(spec,"matrix")
    if not isinstance(raw,list) or not 1<=len(raw)<=6:
        raise InputError("Matrix must have 1..6 rows.")
    n=len(raw)
    mat=[vector(row,n,n) for row in raw]
    rhs=vector(required(spec,"rhs"),n,n)
    solution=eliminate(mat,rhs)
    det=determinant(mat)
    cramer=[]
    for j in range(n):
        replaced=[[rhs[i] if k==j else val for k,val in enumerate(row)] for i,row in enumerate(mat)]
        cramer.append(determinant(replaced)/det)
    candidate=vector(spec["candidate"],n,n) if "candidate" in spec else solution
    residual=[sum((a*x for a,x in zip(row,candidate)),Q())-b for row,b in zip(mat,rhs)]
    checks=[check("elimination_vs_cramer",solution==cramer,"Exact equality from two distinct solve algorithms sharing rational arithmetic."),
            check("real_residual",all(r.re==0 for r in residual),[str(r.re) for r in residual]),
            check("imaginary_residual",all(r.im==0 for r in residual),[str(r.im) for r in residual])]
    changed=list(solution); changed[0]=changed[0]+Q(F(1))
    control=[sum((a*x for a,x in zip(row,changed)),Q())-b for row,b in zip(mat,rhs)]
    checks.append(check("negative_control",any(control),"A unit perturbation in the first solution component must fail."))
    return {"solution":[q.json() for q in solution],"candidate":[q.json() for q in candidate],
            "residual":[q.json() for q in residual]},checks,{
        "claim":"Unique exact solution of the supplied square rational-complex system.",
        "routes":["Gauss-Jordan elimination","Laplace determinants and Cramer's rule","direct residual"],
        "shared":["Fraction arithmetic","complex arithmetic implementation"],
        "limits":["At most 6 unknowns; singular systems are explicitly refused."]}


def fit(spec):
    degree=required(spec,"degree")
    if type(degree) is not int or not 0<=degree<=8:
        raise InputError("degree must be an integer in 0..8.")
    def samples(name,minimum,maximum):
        raw=required(spec,name)
        if not isinstance(raw,list) or not minimum<=len(raw)<=maximum:
            raise InputError(f"{name} needs {minimum}..{maximum} samples.")
        parsed=[]
        for item in raw:
            if not isinstance(item,dict):raise InputError("Each sample must be an object.")
            source=required(item,"source")
            if not isinstance(source,str):raise ProvenanceError("Sample source must be a string identifier.")
            parsed.append((rational(required(item,"x")), number(required(item,"y")),source))
        return parsed
    train=samples("train",degree+1,degree+1)
    heldout=samples("heldout",2,20)
    xs=[v[0] for v in train+heldout]
    if len(set(xs))!=len(xs):raise ProvenanceError("Fit and check x coordinates must all be distinct; numeric aliases are rejected.")
    sources=[v[2] for v in train+heldout]
    if len(set(sources))!=len(sources):raise ProvenanceError("Each sample needs its own unique source identifier.")
    provenance=enforce_provenance([v[2] for v in train],[v[2] for v in heldout],spec.get("parents",{}))
    coeffs=eliminate([[Q(x**i) for i in range(degree+1)] for x,_,_ in train],[v for _,v,_ in train])
    residual=[direct_polynomial(coeffs,x)-y for x,y,_ in heldout]
    checks=[check("declared_data_lineage",True,provenance),
            check("fit_real_residual",all(r.re==0 for r in residual),[str(r.re) for r in residual]),
            check("fit_imaginary_residual",all(r.im==0 for r in residual),[str(r.im) for r in residual]),
            check("evaluation_routes",all(horner(coeffs,x)==direct_polynomial(coeffs,x) for x,_,_ in heldout),"Horner and power-sum evaluations agree."),
            check("negative_control",all((horner(coeffs,x)+Q(F(1)))!=direct_polynomial(coeffs,x) for x,_,_ in heldout),"A unit shift in model output is rejected by the same equality rule.")]
    return {"coefficients":[c.json() for c in coeffs],"heldout":[{
        "source":source,"x":str(x),"observed":y.json(),"predicted":direct_polynomial(coeffs,x).json(),
        "residual":r.json()} for (x,y,source),r in zip(heldout,residual)]},checks,{
        "claim":"Polynomial interpolation with exact agreement at the supplied held-out points.",
        "routes":["Vandermonde solve on training samples","direct evaluation at withheld coordinates"],
        "shared":["Fraction arithmetic","asserted data lineage"],
        "limits":["Finite checks do not prove a universal identity or generalization.","Input lineage history can be falsely declared by the submitter."]}


def root_bracket(spec):
    coeffs=vector(required(spec,"coefficients"))
    if any(c.im for c in coeffs):raise InputError("Root enclosure requires real polynomial coefficients.")
    if not any(coeffs):raise InputError("The zero polynomial has no isolated root bracket.")
    a,b=rational(required(spec,"lower")),rational(required(spec,"upper"))
    if a>=b:raise InputError("Root bracket lower must be smaller than upper.")
    steps=spec.get("steps",48)
    if type(steps) is not int or not 1<=steps<=128:raise InputError("steps must be 1..128.")
    lo,hi=a,b
    fa,fb=horner(coeffs,lo).re,horner(coeffs,hi).re
    if fa*fb>0:raise InputError("Endpoints must have opposite signs or contain an exact endpoint root.")
    if fa==0:hi=lo
    elif fb==0:lo=hi
    else:
        for _ in range(steps):
            mid=(lo+hi)/2; fm=horner(coeffs,mid).re
            if fm==0:lo=hi=mid;break
            if fa*fm<0:hi=mid
            else:lo=mid;fa=fm
    left,right=direct_polynomial(coeffs,lo).re,direct_polynomial(coeffs,hi).re
    checks=[check("interval_inside_input",a<=lo<=hi<=b,"Output enclosure stays inside the supplied interval."),
            check("exact_sign_certificate",left*right<=0,{"left_value":str(left),"right_value":str(right)}),
            check("width_bound",hi-lo<=(b-a)/2**steps,str(hi-lo)),
            check("positive_control",direct_polynomial([Q(-F(1)),Q(F(1))],F(1)).re==0,"Known root of x-1 at x=1.")]
    return {"lower":str(lo),"upper":str(hi),"width":str(hi-lo),"endpoint_values":[str(left),str(right)]},checks,{
        "claim":"Existence of a real root in this rational interval by continuity and exact endpoint signs.",
        "routes":["Horner bisection","power-sum endpoint certificate"],"shared":["Fraction arithmetic","polynomial input"],
        "limits":["Does not establish root uniqueness, nor detect even-multiplicity roots without a suitable bracket."]}


TOOLS={"integrate_polynomial":integrate,"solve_linear":solve,"fit_polynomial":fit,"root_bracket":root_bracket}
FIELDS={
    "integrate_polynomial":{"tool","coefficients","lower","upper","candidate"},
    "solve_linear":{"tool","matrix","rhs","candidate"},
    "fit_polynomial":{"tool","degree","train","heldout","parents"},
    "root_bracket":{"tool","coefficients","lower","upper","steps"},
}

def get_tools():
    from .gw import GW_TOOLS
    from .observations import OBSERVATION_TOOLS
    from .sampling import SAMPLER_TOOLS
    from .inference import gw_joint_inference
    from .conditioning import gw_conditioning
    from .confidence import calibration_bound
    return {**TOOLS, **GW_TOOLS, **OBSERVATION_TOOLS, **SAMPLER_TOOLS, 'gw_joint_inference':gw_joint_inference, 'gw_conditioning':gw_conditioning, 'calibration_bound':calibration_bound}


def get_fields():
    from .gw import GW_FIELDS
    from .observations import OBSERVATION_FIELDS
    from .sampling import SAMPLER_FIELDS
    from .inference import FIELDS as INFERENCE_FIELDS
    from .conditioning import FIELDS as CONDITIONING_FIELDS
    from .confidence import FIELDS as CONFIDENCE_FIELDS
    return {**FIELDS, **GW_FIELDS, **OBSERVATION_FIELDS, **SAMPLER_FIELDS, 'gw_joint_inference':INFERENCE_FIELDS, 'gw_conditioning':CONDITIONING_FIELDS, 'calibration_bound':CONFIDENCE_FIELDS}


def calculate(spec):
    if not isinstance(spec,dict):raise InputError("Request must be a JSON object.")
    tools = get_tools()
    fields = get_fields()
    tool=required(spec,"tool")
    if not isinstance(tool,str) or tool not in tools:raise InputError("Unknown tool; choose one of: "+", ".join(tools))
    extra=set(spec)-fields[tool]
    if extra:raise InputError("Unsupported fields: "+", ".join(sorted(extra)))
    value,checks,contract=tools[tool](spec)
    return {"schema_version":1,"tool":tool,"status":"VERIFIED" if all(c["passed"] for c in checks) else "REJECTED",
            "result":value,"checks":checks,"contract":contract,"input_sha256":digest(spec),
            "arithmetic":contract.get("arithmetic", "exact rational real and imaginary components"),
            "label_scope":"VERIFIED applies only to the stated contract, not to arbitrary scientific correctness."}


def classify_exception(exc):
    if isinstance(exc,MissingInput):return "MISSING_INPUT"
    if isinstance(exc,ProvenanceError):return "PROVENANCE_ERROR"
    if isinstance(exc,InputError):return "INPUT_ERROR"
    if isinstance(exc,ModuleNotFoundError):return "MISSING_DEPENDENCY"
    return "ERROR"

