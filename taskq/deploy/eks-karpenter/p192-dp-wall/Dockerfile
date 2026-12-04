# Runtime for the frozen P-192 DP rho parallel wall-time study: the original run's
# CPython 3.13.18 and cypari2 2.2.9 (bundled PARI 2.19.1), plus awscli for the result upload.
FROM python:3.13.18-slim@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7
ARG SOURCE_REVISION
LABEL org.opencontainers.image.source="https://github.com/isogeny-labs/crypto" \
      org.opencontainers.image.revision="${SOURCE_REVISION}"
COPY bundle/requirements.lock /tmp/requirements.lock
RUN pip install --no-cache-dir --no-deps --only-binary=:all: --require-hashes -r /tmp/requirements.lock \
    && python3 -c "import cypari2; assert cypari2.Pari().version() == (2, 19, 1)" \
    && aws --version \
    && pip freeze --all > /tmp/pip-freeze.txt
COPY bundle /opt/isolab/p192-dp-wall
RUN mv /tmp/pip-freeze.txt /opt/isolab/p192-dp-wall/runtime-packages.txt \
    && chmod -R a-w /opt/isolab/p192-dp-wall \
    && chmod 555 /opt/isolab/p192-dp-wall/run /opt/isolab/p192-dp-wall/verify-artifacts
ENV HOME=/work PYTHONDONTWRITEBYTECODE=1
WORKDIR /work
USER 1000:1000
ENTRYPOINT []
CMD ["/bin/false"]
