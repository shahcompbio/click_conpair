FROM mambaorg/micromamba:2.3.0-debian12-slim AS build
USER root
COPY environment.yml /src/
RUN micromamba create -y -q -p /opt/click_conpair -f /src/environment.yml \
    && micromamba clean -a -y -q
COPY setup.py pyproject.toml README.md LICENSE /src/
COPY click_conpair /src/click_conpair
RUN /opt/click_conpair/bin/python -m pip install --no-cache-dir --no-deps /src

FROM debian:12-slim AS image
COPY --from=build /opt/click_conpair /opt/click_conpair
# Singularity mounts the home and passes the variables of the host: with -I the packages
# in ~/.local or PYTHONPATH are not used instead of the ones here
RUN printf '#!/bin/sh\nexec /opt/click_conpair/bin/python -I -m click_conpair "$@"\n' \
    > /usr/local/bin/click_conpair \
    && chmod 755 /usr/local/bin/click_conpair \
    && click_conpair --version
CMD ["click_conpair", "--help"]

# docker build --target test .
FROM image AS test
RUN /opt/click_conpair/bin/python -m pip install --no-cache-dir "pytest>=7"
COPY tests /src/tests
WORKDIR /src
RUN /opt/click_conpair/bin/python -m pytest -q -p no:cacheprovider tests

# the default is the image without the tests
FROM image
