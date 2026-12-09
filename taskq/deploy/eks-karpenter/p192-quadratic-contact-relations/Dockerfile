FROM public.ecr.aws/aws-cli/aws-cli@sha256:b94fc7612d131f1a3cb76145ba3385c813ad7561ef2c2b60c89fbd5dfee93d39
ARG SOURCE_REVISION
LABEL org.opencontainers.image.source="https://github.com/isogeny-labs/crypto" org.opencontainers.image.revision="${SOURCE_REVISION}"
RUN yum install -y jq coreutils diffutils findutils sed util-linux && yum clean all \
    && for tool in aws bash cmp cp date find jq sed setsid sha256sum sort xargs; do command -v "$tool" || exit 1; done
COPY bundle /opt/isolab/p192-quadratic-contact-relations
RUN chmod 555 /opt/isolab/p192-quadratic-contact-relations/run /opt/isolab/p192-quadratic-contact-relations/verify-artifacts /opt/isolab/p192-quadratic-contact-relations/bin/* \
    && find /opt/isolab/p192-quadratic-contact-relations -type f ! -path '*/bin/*' ! -name run ! -name verify-artifacts -exec chmod 444 {} + \
    && rpm -qa | sort > /opt/isolab/p192-quadratic-contact-relations/runtime-packages.txt
ENV HOME=/work
WORKDIR /work
USER 1000:1000
ENTRYPOINT []
CMD ["/bin/false"]
