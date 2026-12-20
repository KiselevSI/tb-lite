#!/usr/bin/env bash
# bash build-docker-images.sh engine [имена сред]
set -euo pipefail

TARGET="${1:-all}"
if (($#)); then shift; fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TEMP_DOCKER_CONFIG=""

cleanup() {
    if [[ -n "${TEMP_DOCKER_CONFIG:-}" && -d "$TEMP_DOCKER_CONFIG" ]]; then
        rm -rf "$TEMP_DOCKER_CONFIG"
    fi
}

configure_docker_auth() {
    local docker_config_dir docker_config_file creds_store helper

    docker_config_dir="${DOCKER_CONFIG:-$HOME/.docker}"
    docker_config_file="$docker_config_dir/config.json"

    if [[ ! -f "$docker_config_file" ]]; then
        return 0
    fi

    creds_store="$(sed -nE 's/^[[:space:]]*"credsStore"[[:space:]]*:[[:space:]]*"([^"]+)".*$/\1/p' "$docker_config_file" | head -n1)"
    if [[ -z "$creds_store" ]]; then
        return 0
    fi

    helper="docker-credential-$creds_store"
    if command -v "$helper" >/dev/null 2>&1; then
        return 0
    fi

    TEMP_DOCKER_CONFIG="$(mktemp -d /tmp/tb-lite-docker-config.XXXXXX)"
    printf '{\n  "auths": {}\n}\n' > "$TEMP_DOCKER_CONFIG/config.json"
    export DOCKER_CONFIG="$TEMP_DOCKER_CONFIG"

    echo "Предупреждение: helper $helper не найден; используется временный DOCKER_CONFIG без credsStore." >&2
}

trap cleanup EXIT
configure_docker_auth

case "$TARGET" in
    engine|all) python3 environments/docker/build.py "$@"; exit ;;
    reports|reports-only|tables) name=reports ;;
    ann-table|ann-table-only) name=ann_table ;;
    spotyping|spotyping-only) name=spotyping ;;
    *) echo "Использование: bash build-docker-images.sh engine [имена сред]" >&2; exit 2 ;;
esac
if (($#)); then echo "Лишние аргументы для $TARGET" >&2; exit 2; fi
python3 environments/docker/build.py "$name"
