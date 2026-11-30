# Oracle image: the VEP that production runs (115) with LOFTEE pinned at the
# grch38 commit production uses, plus samtools kept off the default PATH so
# the "as deployed" setting (no samtools, as in production) and the
# "corrected" setting (PATH=/opt/samtools/bin:...) share one image.
FROM ensemblorg/ensembl-vep:release_115.0
USER root
RUN apt-get update \
 && apt-get install -y --no-install-recommends samtools \
 && mkdir -p /opt/samtools/bin && mv /usr/bin/samtools /opt/samtools/bin/samtools \
 && rm -rf /var/lib/apt/lists/*
ARG LOFTEE_COMMIT=a46b502a68c812c8ae0c5a5721c0603fe81cae8d
RUN curl -sSfL https://github.com/konradjk/loftee/archive/${LOFTEE_COMMIT}.tar.gz | tar xz -C /opt \
 && mv /opt/loftee-${LOFTEE_COMMIT} /opt/loftee
COPY LoFProbe.pm /opt/loftee/
ENV PERL5LIB=/opt/loftee:${PERL5LIB}
USER vep
