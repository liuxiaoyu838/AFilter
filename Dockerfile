# Tables-only tier of the AFilter deposit: enough to run tools/verify_release.py and every
# verification script that does not need licensed software.
#
# UNTESTED. Offered as a starting point. PyRosetta is licensed and cannot be included.
#
#   docker build -t afilter .
#   docker run --rm -v "$PWD":/work -w /work afilter python tools/verify_release.py
FROM continuumio/miniconda3:24.9.2-0

WORKDIR /opt/afilter
COPY environment.yml .
RUN conda env create -f environment.yml && conda clean -afy
SHELL ["conda", "run", "-n", "afilter", "/bin/bash", "-c"]
ENV PATH=/opt/conda/envs/afilter/bin:$PATH
ENV AFILTER_ROOT=/work
WORKDIR /work
CMD ["python", "tools/verify_release.py"]
