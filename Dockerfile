# Python toolkit CLI image; native engines and reference banks are separate.
# This recipe has not been built in the delivery host (Docker unavailable).
FROM python:3.12.14-slim-bookworm
WORKDIR /workbench
COPY requirements.lock ./
COPY requirements-hdf5-ci.lock ./
RUN python -m pip install --no-cache-dir --only-binary=:all: --require-hashes -r requirements.lock -r requirements-hdf5-ci.lock
COPY . .
RUN useradd --create-home researcher && chown -R researcher:researcher /workbench
USER researcher
ENTRYPOINT ["python", "workbench.py"]
CMD ["doctor"]
