FROM python:3.13.18-slim@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7
ARG SOURCE_REVISION
LABEL org.opencontainers.image.source="https://github.com/isogeny-labs/crypto" \
      org.opencontainers.image.revision="${SOURCE_REVISION}"
COPY bundle/requirements.lock /tmp/requirements.lock
COPY bundle/wheels /tmp/wheels
RUN apt-get update -qq \
    && apt-get install -y --no-install-recommends jq ca-certificates \
    && rm -rf /var/lib/apt/lists/* \
    && pip install --no-cache-dir --no-deps --no-index --find-links=/tmp/wheels \
      --only-binary=:all: --require-hashes -r /tmp/requirements.lock \
    && rm -rf /tmp/wheels \
    && aws --version && jq --version
COPY bundle /opt/isolab/natural-cycle-scaling
RUN install -m755 /opt/isolab/natural-cycle-scaling/natural-cycle-capture /usr/local/bin/ \
      /opt/isolab/natural-cycle-scaling/natural-cycle-analyze \
      /opt/isolab/natural-cycle-scaling/natural-cycle-verify-capture /usr/local/bin/ \
    && chmod -R a-w /opt/isolab/natural-cycle-scaling \
    && chmod 555 /opt/isolab/natural-cycle-scaling/run
ENV HOME=/work
WORKDIR /work
USER 1000:1000
ENTRYPOINT []
CMD ["/bin/false"]
