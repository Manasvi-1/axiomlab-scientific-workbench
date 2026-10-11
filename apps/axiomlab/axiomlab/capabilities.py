"""Versioned registry of reviewed built-in capabilities, never dynamic code."""
from .core import get_fields, get_tools
from .experiments import GRAPH_POLICY
from .runtime import POLICY, source_fingerprint


def capabilities():
    fields=get_fields()
    return {'schema_version':1,'contract_version':2,
        'tools':[{'id':name,'accepted_fields':sorted(fields[name]),'execution':'bounded built-in worker'} for name in sorted(get_tools())],
        'implementation':source_fingerprint(),'execution_policy':POLICY,'experiment_policy':GRAPH_POLICY,
        'extensions':'External code is not loaded from requests. Optional specialist reference runs are CLI-only.'}
