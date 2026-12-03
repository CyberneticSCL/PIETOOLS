function L = cr_lists(name)
% L = CR_LISTS(NAME) is the run list NAME of the reach study: one row per
% run, the arguments of CR_RUN (id, ex, args, solver, tier, caps, tag).
cap = @(tol,maxit,tmo) struct('tol',tol,'maxit',maxit,'timeout',tmo);
none = cap(1e-6,1e5,Inf);       % placeholder for the IPM solvers
S = 'PIETOOLS_stability';
switch name
    case 'smoke'
        L = {'hs2d_N1_f10', S, {'P'}, 'mosek',  'light', none,                 'smoke_hs2d_N1_mosek'
             'hs2d_N1_f10', S, {'P'}, 'cuadmm', 'light', cap(1e-6,20000,600),  'smoke_hs2d_N1_cuadmm'};
    case 'smoke2'
        c2 = cap(1e-6,50000,1200);  c2.dwplus = 1;
        L = {'hs2d_N1_f10', S, {'P'}, 'cuadmm', 'light', c2, 'smoke_hs2d_N1_cuadmm_dw1'};
    case '3d_N1'
        m1 = none;  m1.noraise = true;          % MOSEK on the first pass only
        L = {'hs3d_N1_f10', S, {'P'}, 'mosek',  'light', m1,                    'hs3d_N1_f10_mosek_p1'
             'hs3d_N1_f10', S, {'P'}, 'cuadmm', 'light', cap(1e-6,1e5,2400),    'hs3d_N1_f10_cuadmm'};
    case 'probe3d_N1'
        % size probes: cuADMM capped at 20 iterations measures the program,
        % the build, the export, cuADMM's setup and its time per iteration
        cp = cap(1e-6,20,1800);
        L = {'hs3d_N1_f10', S, {'Q'}, 'cuadmm', 'light',    cp, 'probe_hs3d_N1_Q_light'
             'hs3d_N1_f10', S, {'Q'}, 'cuadmm', 'stripped', cp, 'probe_hs3d_N1_Q_stripped'
             'hs3d_N1_f10', S, {'P'}, 'cuadmm', 'stripped', cp, 'probe_hs3d_N1_P_stripped'};
    case 'probe3d_coupled'
        % coupled 3-D in the cheapest form found ('P', stripped): size,
        % build, export, cuADMM setup and time per iteration
        cp = cap(1e-6,20,3600);
        L = {'lib3d_coupled', S, {'P'}, 'cuadmm', 'stripped', cp, 'probe_lib3d_coupled_P_stripped'
             'hs3d_N2_f10',   S, {'P'}, 'cuadmm', 'stripped', cp, 'probe_hs3d_N2_P_stripped'
             'hs3d_N3_f10',   S, {'P'}, 'cuadmm', 'stripped', cp, 'probe_hs3d_N3_P_stripped'};
    case 'dump3d'
        % the problem files cuADMM receives, for CR_FILL: the run is stopped
        % after 1 s (no CUADMM_TIMING line: the executive errors, recorded),
        % and the work folder is kept
        cdump = cap(1e-6,20,1);  cdump.keepdir = true;
        L = {'hs3d_N1_f10',   S, {'P'}, 'cuadmm', 'stripped', cdump, 'dump_hs3d_N1_P_stripped'
             'lib3d_coupled', S, {'P'}, 'cuadmm', 'stripped', cdump, 'dump_lib3d_coupled_P_stripped'
             'hs3d_N1_f10',   S, {'P'}, 'cuadmm', 'light',    cdump, 'dump_hs3d_N1_P_light'
             'hs3d_N3_f10',   S, {'P'}, 'cuadmm', 'stripped', cdump, 'dump_hs3d_N3_P_stripped'};
    case 'dumpQ'
        % the 'Q' program of the 05:48 probes (setup 1.4 s, pinf stuck at
        % 0.5: suspect factorization), kept for the instrumented build
        cdump = cap(1e-6,20,1);  cdump.keepdir = true;
        L = {'hs3d_N1_f10', S, {'Q'}, 'cuadmm', 'stripped', cdump, 'dump_hs3d_N1_Q_stripped'};
    case '2d_ladder_cu'
        % coupled 2-D, light with the weight MOSEK reached for N = 1 (dw + 1)
        c2 = cap(1e-6,1e5,2700);  c2.dwplus = 1;   c4 = c2;  c4.timeout = 3600;
        L = {'hs2d_N2_f10', S, {'P'}, 'cuadmm', 'light', c2, 'hs2d_N2_f10_cuadmm_dw1'
             'hs2d_N4_f10', S, {'P'}, 'cuadmm', 'light', c4, 'hs2d_N4_f10_cuadmm_dw1'};
    case 'nonstab_small'
        % the non-stability executives in 1-D and 2-D: MOSEK, then cuADMM
        cs = cap(1e-6,30000,900);
        E = {'io1d',  'PIETOOLS_Hinf_gain',      {'Q'}, 'hinf1d_Q'
             'io1d',  'PIETOOLS_Hinf_gain',      {'P'}, 'hinf1d_P'
             'syn1d', 'PIETOOLS_Hinf_estimator', {},    'est1d'
             'syn1d', 'PIETOOLS_Hinf_control',   {},    'ctrl1d'
             'syn1d', 'PIETOOLS_Hinf_OFcontrol', {},    'ofc1d'
             'syn1d', 'PIETOOLS_well_posedness', {},    'wp1d'
             'io1d',  'PIETOOLS_H2_norm',        {'c'}, 'h2c1d'
             'io2d',  'PIETOOLS_Hinf_gain',      {'P'}, 'hinf2d_P'};
        L = cell(0,7);
        for k = 1:size(E,1)
            L(end+1,:) = {E{k,1}, E{k,2}, E{k,3}, 'mosek',  'light', none, [E{k,4} '_mosek']};  %#ok<AGROW>
            L(end+1,:) = {E{k,1}, E{k,2}, E{k,3}, 'cuadmm', 'light', cs,   [E{k,4} '_cuadmm']}; %#ok<AGROW>
        end
    case 'conv3d_N1'
        % convergence on the cheapest 3-D program: MOSEK (tier raise) as the
        % reference, then cuADMM for up to 1.5 h
        L = {'hs3d_N1_f10', S, {'P'}, 'mosek',  'stripped', none,               'hs3d_N1_P_stripped_mosek'
             'hs3d_N1_f10', S, {'P'}, 'cuadmm', 'stripped', cap(1e-6,1e5,5400), 'hs3d_N1_P_stripped_cuadmm'};
    case '3d_hinf'
        L = {'io3d_N1_f10', 'PIETOOLS_Hinf_gain', {'P'}, 'mosek',  'stripped', none,               'hinf3d_N1_P_stripped_mosek'
             'io3d_N1_f10', 'PIETOOLS_Hinf_gain', {'P'}, 'cuadmm', 'stripped', cap(1e-6,1e5,2400), 'hinf3d_N1_P_stripped_cuadmm'};
    case '3d_N2'
        L = {'lib3d_coupled', S, {'P'}, 'cuadmm', 'light', cap(1e-6,1e5,10800), 'lib3d_coupled_cuadmm'};
    case '3d_N3'
        L = {'hs3d_N3_f10', S, {'P'}, 'cuadmm', 'light', cap(1e-6,1e5,7200), 'hs3d_N3_f10_cuadmm'};
    case '2d_ladder'
        c2 = cap(1e-6,1e5,1800);  c2.dwplus = 1;
        L = {'hs2d_N2_f10', S, {'P'}, 'mosek',  'light', none, 'hs2d_N2_f10_mosek'
             'hs2d_N2_f10', S, {'P'}, 'cuadmm', 'light', c2,   'hs2d_N2_f10_cuadmm_dw1'
             'hs2d_N4_f10', S, {'P'}, 'mosek',  'light', none, 'hs2d_N4_f10_mosek'
             'hs2d_N4_f10', S, {'P'}, 'cuadmm', 'light', c2,   'hs2d_N4_f10_cuadmm_dw1'};
    case '2d_N4_cu'
        % the N = 4 row of 2d_ladder_cu alone (that batch was stopped after
        % N = 2 to free the GPU for the timing A/B of the factorization)
        c4 = cap(1e-6,1e5,3600);  c4.dwplus = 1;
        L = {'hs2d_N4_f10', S, {'P'}, 'cuadmm', 'light', c4, 'hs2d_N4_f10_cuadmm_dw1'};
    case '2d_N4_cu_super'
        % N = 4 with the supernodal build (setup), iterations as upstream
        % ('super': supernodal factor converted to simplicial LDL')
        c4 = cap(1e-6,1e5,3600);  c4.dwplus = 1;  c4.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'hs2d_N4_f10', S, {'P'}, 'cuadmm', 'light', c4, 'hs2d_N4_f10_cuadmm_dw1_super'};
    case 'hinf2d_long'
        % the 2-D H-infinity gain of nonstab_small (+42% at 30,000
        % iterations): does cuADMM reach the gain with more iterations?
        L = {'io2d', 'PIETOOLS_Hinf_gain', {'P'}, 'cuadmm', 'light', cap(1e-6,2e5,3000), 'hinf2d_P_cuadmm_200k'};
    case 'f0_3d_hinf_mosek'
        % the 3-D H-infinity gain at r = 0, stripped 'P', MOSEK
        L = {'io3d_N1_f0', 'PIETOOLS_Hinf_gain', {'P'}, 'mosek', 'stripped', none, 'hinf3d_N1_f0_P_stripped_mosek'};
    case 'gpu_queue_1'
        % the 2-D H-infinity gain to 200,000 iterations, then the coupled
        % 2-D four-field program to convergence (setup by the supernodal
        % build; 0.23 s per iteration, N = 2 needed 48,749 iterations)
        c4 = cap(1e-6,3e5,14400);  c4.dwplus = 1;  c4.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'io2d',        'PIETOOLS_Hinf_gain', {'P'}, 'cuadmm', 'light', cap(1e-6,2e5,3000), 'hinf2d_P_cuadmm_200k'
             'hs2d_N4_f10', S,                    {'P'}, 'cuadmm', 'light', c4,                 'hs2d_N4_f10_cuadmm_dw1_super_long'};
    case 'mosek_2d_N4'
        % the MOSEK reference of the coupled 2-D four-field program (tier
        % raise); the RAM watchdog stops it below 2.5 GB free
        L = {'hs2d_N4_f10', S, {'P'}, 'mosek', 'light', none, 'hs2d_N4_f10_mosek'};
    case 'f0_3d_cu'
        % 3-D one field at r = 0, stripped 'P', cuADMM (supernodal setup)
        % to convergence; runs beside gpu_queue_1 (each iteration is a CPU
        % solve with the GPU idle about 80% of the time, 08:0x)
        c0 = cap(1e-6,2e5,9000);  c0.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'hs3d_N1_f0', S, {'P'}, 'cuadmm', 'stripped', c0, 'hs3d_N1_f0_P_stripped_cuadmm_super'};
    case 'probe1d'
        % coupled 1-D ladder at half the stability limit, light, first pass:
        % size probes (cuADMM, supernodal setup, 20 iterations) for
        % n = 8, 16, 32, 64, to choose the MOSEK references (RAM) and the
        % cuADMM runs
        cp = cap(1e-6,20,900);  cp.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = cell(0,7);
        for n = [8 16 32 64]
            L(end+1,:) = {sprintf('hs1d_N%d_f50',n), S, {'P'}, 'cuadmm', 'light', cp, sprintf('probe_hs1d_N%d_f50_super',n)};  %#ok<AGROW>
        end
    case 'mosek_1d'
        % MOSEK references of the coupled 1-D ladder (tier raise): is the
        % first pass the program that certifies?
        L = {'hs1d_N8_f50',  S, {'P'}, 'mosek', 'light', none, 'hs1d_N8_f50_mosek'
             'hs1d_N16_f50', S, {'P'}, 'mosek', 'light', none, 'hs1d_N16_f50_mosek'};
    case 'cu_1d'
        % cuADMM to convergence on the coupled 1-D ladder, first pass,
        % supernodal setup; beside gpu_queue_1 (one CPU core each)
        c16 = cap(1e-6,2e5,3600);  c16.exe = '~/cuADMM_chol/cuadmm_super.sh';
        c32 = c16;  c32.timeout = 7200;
        L = {'hs1d_N16_f50', S, {'P'}, 'cuadmm', 'light', c16, 'hs1d_N16_f50_cuadmm_super'
             'hs1d_N32_f50', S, {'P'}, 'cuadmm', 'light', c32, 'hs1d_N32_f50_cuadmm_super'};
    case 'cu_1d_N64'
        % cuADMM to convergence on the 64-field 1-D ladder (m 180,288; MOSEK's
        % dense Schur complement alone would be 260 GB)
        c64 = cap(1e-6,2e5,9000);  c64.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'hs1d_N64_f50', S, {'P'}, 'cuadmm', 'light', c64, 'hs1d_N64_f50_cuadmm_super'};
    case 'hinf1d_N16'
        % the H-infinity gain at scale: coupled 1-D, 16 fields, 'Q' (the
        % form that landed within 5e-6 on one field), MOSEK then cuADMM
        % capped at 30,000 iterations as in nonstab_small
        cq = cap(1e-6,30000,1800);  cq.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'io1d_N16_f50', 'PIETOOLS_Hinf_gain', {'Q'}, 'mosek',  'light', none, 'hinf1d_N16_Q_mosek'
             'io1d_N16_f50', 'PIETOOLS_Hinf_gain', {'Q'}, 'cuadmm', 'light', cq,   'hinf1d_N16_Q_cuadmm_super'};
    case 'probe_hinf1d_N32'
        % size probe, the gain 'Q' at 32 coupled 1-D fields (20 iterations)
        cq = cap(1e-6,20,1800);  cq.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'io1d_N32_f50', 'PIETOOLS_Hinf_gain', {'Q'}, 'cuadmm', 'light', cq, 'probe_hinf1d_N32_Q_super'};
    case 'hinf1d_N32'
        % the gain 'Q' at 32 coupled 1-D fields to convergence (cap 3 h)
        cq = cap(1e-6,1e5,10800);  cq.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'io1d_N32_f50', 'PIETOOLS_Hinf_gain', {'Q'}, 'cuadmm', 'light', cq, 'hinf1d_N32_Q_cuadmm_super'};
    case 'dump1d_N96'
        % the 96-field 1-D ladder, kept for CR_FILL: between n = 64 (3.9e8)
        % and n = 128 (5.2e9), near cuADMM's index range?
        cdump = cap(1e-6,20,1);  cdump.keepdir = true;
        L = {'hs1d_N96_f50', S, {'P'}, 'cuadmm', 'light', cdump, 'dump_hs1d_N96_f50'};
    case 'cu_1d_N96_sk'
        % cuADMM to convergence on the 96-field 1-D ladder; superkeep: the
        % 'super' conversion would hold two factors (22 B per entry) in WSL
        c96 = cap(1e-6,1e5,10800);  c96.exe = '~/cuADMM_chol/cuadmm_superkeep.sh';
        L = {'hs1d_N96_f50', S, {'P'}, 'cuadmm', 'light', c96, 'hs1d_N96_f50_cuadmm_superkeep'};
    case 'cu_1d_N80_sk'
        % cuADMM to convergence on the 80-field 1-D ladder (nnz(L) about
        % 1e9 by interpolation between n = 64 and 96); superkeep for WSL RAM
        c80 = cap(1e-6,1e5,9000);  c80.exe = '~/cuADMM_chol/cuadmm_superkeep.sh';
        L = {'hs1d_N80_f50', S, {'P'}, 'cuadmm', 'light', c80, 'hs1d_N80_f50_cuadmm_superkeep'};
    case 'q2d_N1'
        % the 'Q' stability form on the 2-D one-field case of the smoke test
        % ('P' with dw + 1: 2.1e-6 at 50,000 iterations): MOSEK, then cuADMM
        L = {'hs2d_N1_f10', S, {'Q'}, 'mosek',  'light', none,                'q2d_N1_mosek'
             'hs2d_N1_f10', S, {'Q'}, 'cuadmm', 'light', cap(1e-6,50000,900), 'q2d_N1_cuadmm'};
    case 'q2d_N2N4'
        % the 'Q' stability form on the coupled 2-D ladder: N = 2 (MOSEK and
        % cuADMM), then N = 4 cuADMM (MOSEK cannot hold the 'P' program)
        c2 = cap(1e-6,50000,900);   c2.exe = '~/cuADMM_chol/cuadmm_super.sh';
        c4 = cap(1e-6,50000,1800);  c4.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'hs2d_N2_f10', S, {'Q'}, 'mosek',  'light', none, 'q2d_N2_mosek'
             'hs2d_N2_f10', S, {'Q'}, 'cuadmm', 'light', c2,   'q2d_N2_cuadmm_super'
             'hs2d_N4_f10', S, {'Q'}, 'cuadmm', 'light', c4,   'q2d_N4_cuadmm_super'};
    case 'ab_q2d_N2'
        % installed cuADMM (simplicial setup) against the supernodal copy, to
        % convergence on one program, caps as q2d_N2N4: does the factorization
        % change the iteration count? keepdir: the problem files are compared
        % (identical input), then deleted
        ci = cap(1e-6,50000,900);  ci.keepdir = true;
        cs = ci;  cs.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'hs2d_N2_f10', S, {'Q'}, 'cuadmm', 'light', ci, 'ab_q2d_N2_installed'
             'hs2d_N2_f10', S, {'Q'}, 'cuadmm', 'light', cs, 'ab_q2d_N2_super'};
    case 'dump_q2d_N2'
        % the program of ab_q2d_N2, kept for the timing rotation of the
        % cuADMM builds (ab_time.sh)
        cdump = cap(1e-6,20,1);  cdump.keepdir = true;
        L = {'hs2d_N2_f10', S, {'Q'}, 'cuadmm', 'light', cdump, 'dump_q2d_N2'};
    case 'dump1d_N128'
        % the 128-field 1-D ladder, kept for CR_FILL: where does the 1-D
        % factor pass cuADMM's index range?
        cdump = cap(1e-6,20,1);  cdump.keepdir = true;
        L = {'hs1d_N128_f50', S, {'P'}, 'cuadmm', 'light', cdump, 'dump_hs1d_N128_f50'};
    case 'dump2d_N8'
        % the coupled 2-D eight-field program, kept for CR_FILL and a direct
        % run of the instrumented build (MATLAB exits before cuADMM loads it:
        % the build and the solver do not hold RAM at the same time)
        cdump = cap(1e-6,20,1);  cdump.keepdir = true;  cdump.dwplus = 1;
        L = {'hs2d_N8_f10', S, {'P'}, 'cuadmm', 'light', cdump, 'dump_hs2d_N8_P_light_dw1'};
    case 'probe2d_N8'
        % size probe, coupled 2-D eight fields: program, build, supernodal
        % setup, time per iteration (20 iterations)
        c8 = cap(1e-6,20,3600);  c8.dwplus = 1;  c8.exe = '~/cuADMM_chol/cuadmm_super.sh';
        L = {'hs2d_N8_f10', S, {'P'}, 'cuadmm', 'light', c8, 'probe_hs2d_N8_f10_dw1_super'};
    case 'mosek_2d_N2'
        % the MOSEK reference of the coupled 2-D ladder, N = 2 (tier raise)
        L = {'hs2d_N2_f10', S, {'P'}, 'mosek', 'light', none, 'hs2d_N2_f10_mosek'};
    case 'f0_3d_mosek'
        % 3-D one field at r = 0 (pure heat), stripped 'P': is there a
        % feasible 3-D program within cuADMM's factorization limits?
        L = {'hs3d_N1_f0', S, {'P'}, 'mosek', 'stripped', none, 'hs3d_N1_f0_P_stripped_mosek'};
    case 'sol_q3d_N1'
        % Sol, 11/30 (job 1): one 3-D field, 'Q' form, on an 80 GB A100 (the
        % 24 GB 4090 ran out of memory loading A); supernodal setup with
        % final_resymbol. Cap 12,000 iterations; the timeout (9.5 h) is a
        % backstop only, since a run it stops returns no solution.
        cq = cap(1e-6,12000,34200);
        cq.exe = '/scratch/mpeet/pietools/solvers/cuADMM_chol/cuadmm_superresym.sh';
        L = {'hs3d_N1_f10', S, {'Q'}, 'cuadmm', 'light', cq, 'sol_hs3d_N1_Q'};
    case 'sol_dump3d_N2_Q'
        % Sol, 11/30 (job 2): two coupled 3-D fields (library example), 'Q'
        % form: build and export only, for CR_FILL. /bin/true prints no
        % CUADMM_TIMING line, so the executive errors (recorded) and the
        % kept folder holds the problem files.
        cd2 = cap(1e-6,20,60);  cd2.keepdir = true;  cd2.exe = '/bin/true';
        L = {'lib3d_coupled', S, {'Q'}, 'cuadmm', 'light', cd2, 'sol_dump_lib3d_coupled_Q'};
    case 'h2h_dump_q2d'
        % 11/30 head-to-head of GPU first-order solvers: the problem files of
        % the 2-D 'Q' two- and four-field programs (as q2d_N2N4), no solve
        % (/bin/true prints no CUADMM_TIMING: the executive errors, recorded)
        ch = cap(1e-6,20,60);  ch.keepdir = true;  ch.exe = '/bin/true';
        L = {'hs2d_N2_f10', S, {'Q'}, 'cuadmm', 'light', ch, 'h2h_q2d_N2'
             'hs2d_N4_f10', S, {'Q'}, 'cuadmm', 'light', ch, 'h2h_q2d_N4'};
    case 'h2h_dump_q3d'
        % 11/30 21:20, maintainer: "try CARDAL": the problem files of the 3-D
        % one-field 'Q' program of sol_q3d_N1 (cuADMM, Sol 2714346), no solve
        ch = cap(1e-6,20,60);  ch.keepdir = true;  ch.exe = '/bin/true';
        L = {'hs3d_N1_f10', S, {'Q'}, 'cuadmm', 'light', ch, 'h2h_q3d_N1'};
    otherwise
        error('cr_lists:name','unknown list %s',name);
end
end
