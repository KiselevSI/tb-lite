FROM mambaorg/micromamba@sha256:8d0d4cad074afe3ac93b58dce88bd2659153d3fa6de3a6968f501710e8d3c832 AS runtime
USER root
SHELL ["/bin/bash", "-o", "pipefail", "-c"]
ARG TB_ENV
COPY linux-64/${TB_ENV}.lock /tmp/environment.lock
RUN --mount=type=cache,target=/opt/conda/pkgs,sharing=locked micromamba create -y -p /opt/tblite -f /tmp/environment.lock
ENV PATH="/opt/tblite/bin:${PATH}" CONDA_PREFIX=/opt/tblite LANG=C.UTF-8 LC_ALL=C.UTF-8
ARG LOCK_SHA256
LABEL org.tb-lite.conda-lock-sha256=${LOCK_SHA256}
ENTRYPOINT []
CMD ["/bin/bash"]

FROM runtime AS profiler
# COPY merges directories: remove the database bundled by the Conda package first.
RUN rm -rf /opt/tblite/share/tbprofiler/tbdb
COPY --from=staphb/tbprofiler@sha256:236d5eba767b7dd565a7d2674cdb8adfc56f28751acbf6b5ff61784c22bf64cf /opt/conda/share/tbprofiler/tbdb/ /opt/tblite/share/tbprofiler/tbdb/
RUN python -c "import json; assert json.load(open('/opt/tblite/share/tbprofiler/tbdb/variables.json'))['version']['commit'] == '13b6ed45'"

FROM runtime AS spotyping
COPY linux-64/spotyping-python2.lock /tmp/python2.lock
RUN --mount=type=cache,target=/opt/conda/pkgs,sharing=locked micromamba create -y -p /opt/spot-python -f /tmp/python2.lock
ENV PATH="/opt/spot-python/bin:${PATH}"
RUN SpoTyping.py --version && blastn -version

FROM runtime AS tblg
COPY tblg-requirements.txt /tmp/requirements.txt
RUN python -m pip install --no-cache-dir --require-hashes --no-deps -r /tmp/requirements.txt && python -m pip check && tblg --version
