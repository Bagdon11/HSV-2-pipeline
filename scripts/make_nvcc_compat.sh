#!/usr/bin/env bash
# Create a glibc-header overlay at /opt/nvcc-compat that drops the noexcept
# (__THROW) spec from cospi/sinpi/rsqrt declarations when compiled by nvcc.
#
# Why: glibc 2.43 (Ubuntu 26.04) declares these C23 math functions with
# noexcept(true); CUDA's crt/math_functions.h declares them with no exception
# spec. When a .cu file sees both, the noexcept-bearing redeclaration is
# ill-formed ("exception specification is incompatible"). The overlay shadows
# <bits/mathcalls.h> only on the include path and only changes behavior under
# __CUDACC__; normal gcc compilations get the original lines verbatim.
set -euo pipefail

OVERLAY=/opt/nvcc-compat
SRC=/usr/include/x86_64-linux-gnu/bits/mathcalls.h
mkdir -p "$OVERLAY/bits"
cp "$SRC" "$OVERLAY/bits/mathcalls.h"

for fn in cospi sinpi rsqrt; do
    python3 - "$OVERLAY/bits/mathcalls.h" "$fn" <<'PYEOF'
import re, sys
path, fn = sys.argv[1], sys.argv[2]
text = open(path).read()
orig = f"__MATHCALL_VEC ({fn},, (_Mdouble_ __x));"
assert orig in text, f"{orig!r} not found"
repl = (f"#if !defined(__CUDACC__)\n"
        f"{orig}\n"
        f"#endif  /* nvcc compat: CUDA's crt/math_functions.h declares {fn}; "
        f"a second C-linkage declaration here is ill-formed */")
open(path, "w").write(text.replace(orig, repl))
print(f"patched {fn}")
PYEOF
done
echo "overlay ready at $OVERLAY"
