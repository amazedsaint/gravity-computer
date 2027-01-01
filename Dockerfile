FROM python:3.12-slim-bookworm
WORKDIR /project
ENV OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
    PATH="/opt/lean/bin:${PATH}"

RUN apt-get update && apt-get install -y --no-install-recommends \
        bash ca-certificates curl g++ git libatomic1 libgmp10 zstd \
    && rm -rf /var/lib/apt/lists/*

COPY lean-toolchain ./
RUN set -eu; \
    test "$(cat lean-toolchain)" = leanprover/lean4:v4.34.1; \
    case "$(dpkg --print-architecture)" in \
      amd64) archive=lean-4.34.1-linux.tar.zst; \
        digest=47bf4bbd78f70c2e9670598ab7124d92b6efb7330ff33e5fbb4030f6fd72e4e4 ;; \
      arm64) archive=lean-4.34.1-linux_aarch64.tar.zst; \
        digest=fdb974c2cdb4627e090d5d4007b913e09d13c4868720fb5594e22808b3de9e37 ;; \
      *) echo "Unsupported architecture" >&2; exit 1 ;; \
    esac; \
    curl --fail --silent --show-error --location --retry 3 \
        "https://github.com/leanprover/lean4/releases/download/v4.34.1/$archive" -o /tmp/lean.tar.zst; \
    echo "$digest  /tmp/lean.tar.zst" | sha256sum --check -; \
    mkdir /opt/lean; \
    tar --zstd -xf /tmp/lean.tar.zst --strip-components=1 -C /opt/lean; \
    rm /tmp/lean.tar.zst; \
    lean --version

COPY requirements.txt ./
RUN python3 -m pip install --no-cache-dir --only-binary=:all: \
        -r requirements.txt numpy==2.4.1 scipy==1.17.1

COPY . .
RUN chmod -R a+rX /project
ENV HOME=/tmp
USER 65532:65532
CMD ["bash", "tools/check.sh"]
