#!/bin/bash
# Container entry point: give the current uid a home and a passwd entry, load
# OpenFOAM, build the PCM fvOption library if needed, then run the command.
export HOME="${HOME:-/tmp/home}"
mkdir -p "$HOME" 2>/dev/null || { export HOME=/tmp/home; mkdir -p "$HOME"; }
if ! whoami >/dev/null 2>&1; then
    # This uid has no passwd entry: serve one through nss_wrapper (LD_PRELOAD,
    # inherited by mpirun's processes) instead of editing /etc/passwd.
    export NSS_WRAPPER_PASSWD="$HOME/.nss_passwd" NSS_WRAPPER_GROUP=/etc/group
    { cat /etc/passwd; echo "pcm:x:$(id -u):$(id -g):pcm:${HOME}:/bin/bash"; } > "$NSS_WRAPPER_PASSWD"
    export LD_PRELOAD="libnss_wrapper.so${LD_PRELOAD:+:$LD_PRELOAD}"
fi
export USER="$(whoami)"

# OpenFOAM's bashrc reads its own arguments (name=value settings, or files to
# source): hide the container command from it, or e.g. `bash script.sh` would
# have script.sh sourced inside the bashrc.
cmd=("$@")
set --
# shellcheck disable=SC1090
source "/usr/lib/openfoam/openfoam${OF_VERSION}/etc/bashrc"
set -- "${cmd[@]}"

if [ -x /work/openfoam/Allwmake ] \
   && [ ! -f "$FOAM_USER_LIBBIN/libpcmEnthalpyPorosity.so" ]; then
    echo "[pcm-entrypoint] compiling libpcmEnthalpyPorosity.so ..."
    ( cd /work/openfoam && ./Allwmake > "$HOME/log.wmake" 2>&1 ) \
        || { echo "[pcm-entrypoint] wmake failed:"; tail -40 "$HOME/log.wmake"; exit 1; }
fi
exec "$@"
