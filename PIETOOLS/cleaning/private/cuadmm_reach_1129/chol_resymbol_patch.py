# Second patch of the COPY ~/cuADMM_chol (never ~/cuADMM, the build PIETOOLS
# calls), applied after chol_variant_patch.py, reach study 11/29/2026 (evening):
# - CUADMM_CHOL=superresym: as "super", and CHOLMOD's final_resymbol drops the
#   explicit zeros that relaxed supernodal amalgamation stored in L, when the
#   factor is converted to simplicial (cuADMM leaves final_resymbol false);
# - the setup prints the entries stored in L, which every solve passes over
#   (column counts of a simplicial factor, block storage of a supernodal one).
import os, sys
f = os.path.expanduser('~/cuADMM_chol/include/cuadmm/cholesky_cpu.h')
s = open(f).read()
if 'superresym' in s:
    sys.exit('already patched')

def rep(old, new, optional=False):
    global s
    c = s.count(old)
    if optional and c == 0:
        return
    if c != 1:
        sys.exit('pattern count %d: %r' % (c, old[:60]))
    s = s.replace(old, new)

# the first patch's comment claimed unchanged iterations; the time per
# iteration is what this patch measures
rep('        // the solves, so the iterations are unchanged; "superkeep",\n',
    '        // the solves; "superkeep",\n', optional=True)

rep('        if (mode && (std::strcmp(mode, "super") == 0 || std::strcmp(mode, "superkeep") == 0))\n'
    '        {\n'
    '            this->cc.supernodal = CHOLMOD_SUPERNODAL;\n'
    '            if (std::strcmp(mode, "superkeep") == 0)\n'
    '                this->cc.final_asis = true;\n'
    '        }\n',
    '        if (mode && (std::strcmp(mode, "super") == 0 || std::strcmp(mode, "superkeep") == 0\n'
    '                     || std::strcmp(mode, "superresym") == 0))\n'
    '        {\n'
    '            this->cc.supernodal = CHOLMOD_SUPERNODAL;\n'
    '            if (std::strcmp(mode, "superkeep") == 0)\n'
    '                this->cc.final_asis = true;\n'
    '            // "superresym": as "super", and the conversion to simplicial drops\n'
    '            // the explicit zeros of relaxed supernodal amalgamation\n'
    '            if (std::strcmp(mode, "superresym") == 0)\n'
    '                this->cc.final_resymbol = true;\n'
    '        }\n')

rep('this->cc.status);\n        std::fflush(stdout);\n',
    'this->cc.status);\n        std::fflush(stdout);\n'
    '        if (this->chol_fac_L)\n'
    '        {\n'
    '            // entries stored in L, which every solve passes over\n'
    '            double stored = 0;\n'
    '            if (this->chol_fac_L->is_super)\n'
    '                stored = (double) this->chol_fac_L->xsize;\n'
    '            else\n'
    '                for (size_t j = 0; j < this->chol_fac_L->n; j++)\n'
    '                    stored += ((int *) this->chol_fac_L->nz)[j];\n'
    '            std::printf("CHOL stored entries %.6g (analysis nnz(L) %.6g), is_super %d, is_ll %d\\n",\n'
    '                        stored, this->cc.lnz, (int) this->chol_fac_L->is_super,\n'
    '                        (int) this->chol_fac_L->is_ll);\n'
    '            std::fflush(stdout);\n'
    '        }\n')

open(f, 'w').write(s)
print('patched', f)
