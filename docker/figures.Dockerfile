# R environment of the manuscript figures: the Ubuntu 26.04 R 4.5.2 packages and fonts they were drawn
# with, so `ggym paper fig1` renders the same pixels. Build:
#   docker build -f docker/figures.Dockerfile -t ggym-figures docker
# and point the tool at it: GGYM_RSCRIPT="docker run --rm -u $(id -u):$(id -g) -v {dir}:{dir} -w {dir} ggym-figures Rscript"
FROM ubuntu:26.04
ENV DEBIAN_FRONTEND=noninteractive LANG=C.UTF-8
RUN apt-get update && apt-get install -y --no-install-recommends \
      r-base-core r-recommended r-cran-ggplot2 r-cran-patchwork r-cran-ragg r-cran-data.table r-cran-ggrepel \
      r-cran-readr r-cran-dplyr r-cran-tidyr r-cran-forcats r-cran-scales r-cran-remotes \
      fontconfig fonts-noto-core fonts-noto-mono fonts-noto-cjk fonts-noto-color-emoji fonts-dejavu-core \
      fonts-liberation fonts-urw-base35 fonts-ubuntu ca-certificates \
    && rm -rf /var/lib/apt/lists/*
RUN Rscript -e 'remotes::install_version("ggnewscale", "0.5.2", repos = "https://cloud.r-project.org", upgrade = "never")'
