#!/bin/bash
# Download only on the login host. Installation is a separate Slurm step.
set -eo pipefail
export CFD_STORE="${CFD_STORE:-$PWD/.cfd}"
ls "$HOME/bulk/shared"/{benchmarks,models,datasets}
mkdir -p "$CFD_STORE/wheels"
if [[ ! -e "$CFD_STORE/venv/bin/python" ]]; then python3 -m venv --without-pip "$CFD_STORE/venv"; fi
if [[ ! -x "$CFD_STORE/venv/bin/node" ]]; then cp "$(command -v node)" "$CFD_STORE/venv/bin/"; fi
(
 cd "$CFD_STORE"
 if [[ ! -s noto.otf ]]; then
    curl -fsSL --retry 3 -C - https://raw.githubusercontent.com/notofonts/noto-cjk/Sans2.004/Sans/OTF/SimplifiedChinese/NotoSansCJKsc-Regular.otf -o noto.otf
 fi
 echo '2c76254f6fc379fddfce0a7e84fb5385bb135d3e399294f6eeb6680d0365b74b  noto.otf' | sha256sum -c -
 if [[ ! -f pip-25.2-py3-none-any.whl ]]; then
    curl -fsSL --retry 3 https://pypi.org/pypi/pip/25.2/json -o pip.json
    url=$(python3 -c "import json;print(next(v['url'] for v in json.load(open('pip.json'))['urls'] if v['filename'].endswith('.whl')))")
    curl -fsSL --retry 3 -C - "$url" -o pip-25.2-py3-none-any.whl
 fi
 echo '6d67a2b4e7f14d8b31b8b52648866fa717f45a1eb70e83002f4331d07e953717  pip-25.2-py3-none-any.whl' | sha256sum -c -
)
if ! (cd "$CFD_STORE/wheels" && sha256sum --status -c "$OLDPWD/cfd/wheels.sha256"); then
    PYTHONPATH=$(echo "$CFD_STORE"/pip-*.whl) "$CFD_STORE/venv/bin/python" -m pip download --only-binary=:all: -d "$CFD_STORE/wheels" -r cfd/requirements.txt
    (cd "$CFD_STORE/wheels" && sha256sum -c "$OLDPWD/cfd/wheels.sha256")
fi
