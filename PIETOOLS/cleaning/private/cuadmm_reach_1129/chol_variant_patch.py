# Patches the COPY ~/cuADMM_chol (never ~/cuADMM, the build PIETOOLS calls)
# for the factorization experiment of the reach study, 11/29/2026:
# CUADMM_CHOL selects CHOLMOD's factorization of A A' and the setup prints
# the time of A A', of the analysis and of the factorization, nnz(L) and
# the flop count. Upstream fixes CHOLMOD_SIMPLICIAL: no BLAS, one core.
import os, sys
f = os.path.expanduser('~/cuADMM_chol/include/cuadmm/cholesky_cpu.h')
s = open(f).read()
if 'getenv("CUADMM_CHOL")' in s:
    sys.exit('already patched')

def rep(old, new):
    global s
    if s.count(old) != 1:
        sys.exit('pattern count %d: %r' % (s.count(old), old[:60]))
    s = s.replace(old, new)

rep('#include <cholmod.h>\n',
    '#include <cholmod.h>\n#include <chrono>\n#include <cstdio>\n#include <cstdlib>\n#include <cstring>\n')

rep('        cholmod_sparse *chol_sp_AAt_1 = cholmod_aat(\n'
    '            this->chol_sp_A, NULL, 0, 1, &this->cc);\n',
    '        auto t_aat = std::chrono::steady_clock::now();\n'
    '        cholmod_sparse *chol_sp_AAt_1 = cholmod_aat(\n'
    '            this->chol_sp_A, NULL, 0, 1, &this->cc);\n'
    '        std::printf("CHOL aat %.1f s, nnz(AAt) %.6g\\n",\n'
    '                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t_aat).count(),\n'
    '                    (double) cholmod_nnz(chol_sp_AAt_1, &this->cc));\n'
    '        std::fflush(stdout);\n')

rep('        this->chol_fac_L = cholmod_analyze(this->chol_sp_AAt, &this->cc);\n'
    '        cholmod_factorize(this->chol_sp_AAt, this->chol_fac_L, &this->cc);\n',
    '        // CUADMM_CHOL: unset or "simplicial", simplicial LDL\' (upstream);\n'
    '        // "super", supernodal LL\' (BLAS-3) converted to simplicial LDL\' for\n'
    '        // the solves; "superkeep",\n'
    '        // supernodal LL\' kept for the solves\n'
    '        const char *mode = std::getenv("CUADMM_CHOL");\n'
    '        if (mode && (std::strcmp(mode, "super") == 0 || std::strcmp(mode, "superkeep") == 0))\n'
    '        {\n'
    '            this->cc.supernodal = CHOLMOD_SUPERNODAL;\n'
    '            if (std::strcmp(mode, "superkeep") == 0)\n'
    '                this->cc.final_asis = true;\n'
    '        }\n'
    '        auto t0 = std::chrono::steady_clock::now();\n'
    '        this->chol_fac_L = cholmod_analyze(this->chol_sp_AAt, &this->cc);\n'
    '        auto t1 = std::chrono::steady_clock::now();\n'
    '        cholmod_factorize(this->chol_sp_AAt, this->chol_fac_L, &this->cc);\n'
    '        auto t2 = std::chrono::steady_clock::now();\n'
    '        std::printf("CHOL mode %s: analyze %.1f s, factorize %.1f s, nnz(L) %.6g, flops %.6g, is_super %d, status %d\\n",\n'
    '                    mode ? mode : "simplicial",\n'
    '                    std::chrono::duration<double>(t1 - t0).count(),\n'
    '                    std::chrono::duration<double>(t2 - t1).count(),\n'
    '                    this->cc.lnz, this->cc.fl, (this->chol_fac_L ? (int) this->chol_fac_L->is_super : -1), this->cc.status);\n'
    '        std::fflush(stdout);\n')

open(f, 'w').write(s)
print('patched', f)
