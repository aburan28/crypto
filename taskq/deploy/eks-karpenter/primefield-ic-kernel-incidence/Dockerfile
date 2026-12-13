FROM public.ecr.aws/aws-cli/aws-cli@sha256:b94fc7612d131f1a3cb76145ba3385c813ad7561ef2c2b60c89fbd5dfee93d39 AS awscli
FROM debian:trixie-slim@sha256:62bd423aeee912639ca8ee681c2b762cb3e25137e0a92b20be455898a9f034ad
ARG SOURCE_REVISION
LABEL org.opencontainers.image.source="https://github.com/isogeny-labs/crypto" org.opencontainers.image.revision="${SOURCE_REVISION}"
COPY --from=awscli /usr/local/aws-cli /usr/local/aws-cli
RUN apt-get update && apt-get install -y --no-install-recommends \
      bash coreutils diffutils findutils jq libgmp10 libgomp1 procps time util-linux \
    && rm -rf /var/lib/apt/lists/* \
    && ln -s /usr/local/aws-cli/v2/current/bin/aws /usr/local/bin/aws \
    && for tool in aws bash cmp date find jq prlimit setsid sha256sum sort timeout; do command -v "$tool" || exit 1; done \
    && test -x /usr/bin/time
COPY bundle /opt/isolab/primefield-ic-kernel-incidence
RUN chmod 0555 /opt/isolab/primefield-ic-kernel-incidence/run /opt/isolab/primefield-ic-kernel-incidence/verify-artifacts \
      /opt/isolab/primefield-ic-kernel-incidence/bin/* \
    && find /opt/isolab/primefield-ic-kernel-incidence -type f \
      ! -path '*/bin/*' ! -name run ! -name verify-artifacts -exec chmod 0444 {} + \
    && dpkg-query -W -f='${Package} ${Version}\n' | sort \
      > /opt/isolab/primefield-ic-kernel-incidence/runtime-packages.txt
ENV HOME=/work
WORKDIR /work
USER 1000:1000
ENTRYPOINT []
CMD ["/bin/false"]
