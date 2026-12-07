FROM public.ecr.aws/aws-cli/aws-cli@sha256:b94fc7612d131f1a3cb76145ba3385c813ad7561ef2c2b60c89fbd5dfee93d39
ARG METADATA_REVISION
ARG INSTRUMENT_REVISION
LABEL org.opencontainers.image.source="https://github.com/isogeny-labs/crypto" \
      org.opencontainers.image.revision="${INSTRUMENT_REVISION}" \
      org.opencontainers.image.vendor-metadata-revision="${METADATA_REVISION}"
RUN yum install -y jq coreutils diffutils findutils git sed time util-linux && yum clean all \
    && for tool in aws bash cmp cp date find git jq sed setsid sha256sum sort taskset time xargs; do \
         command -v "$tool" || exit 1; \
       done
COPY bundle /opt/isolab/lfd-pf-coupled-divisors
RUN chmod 555 /opt/isolab/lfd-pf-coupled-divisors/run \
      /opt/isolab/lfd-pf-coupled-divisors/verify-artifacts \
      /opt/isolab/lfd-pf-coupled-divisors/bin/* \
    && find /opt/isolab/lfd-pf-coupled-divisors -type f \
      ! -path '*/bin/*' ! -name run ! -name verify-artifacts \
      -exec chmod 444 {} + \
    && rpm -qa | sort > /opt/isolab/lfd-pf-coupled-divisors/runtime-packages.txt
ENV HOME=/work
WORKDIR /work
USER 1000:1000
ENTRYPOINT []
CMD ["/bin/false"]
