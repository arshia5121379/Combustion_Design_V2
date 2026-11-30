classdef CombustorAfterburner
    methods (Static)

function G = ab_growth(r, s)
% shear/mixing-layer growth d(delta)/dx divided by C_delta, Eq. (9.56) as printed
% (r = U2/U1, s = rho2/rho1)
ss = sqrt(s);
G = ((1 - r)/(1 + ss*r))*((1 + ss)/2)* ...
    (1 - ((1 - ss)/(1 + ss))/(1 + 1.29*(1 + r)/(1 - r)));
end

%% ======================================================================
%%  MAIN BURNER  (Sec. 9.2, example Sec. 9.4.1)
%% ======================================================================


function A = design_afterburner(R)
C = CombustorCore.consts();
K = CombustorAfterburner.kin_mechanism();
rep = {};
fprintf('\n=== AFTERBURNER: Sec. 9.3 procedure (defaults = Sec. 9.4.2 example) ===\n');

%% Step 1: station data (Tables 9.E1, 9.E5)
fprintf('--- Step 1: station data (Tables 9.E1, 9.E5) ---\n');
I.mdot6  = CombustorCore.ask('Core-gas mass flow at station 6 [kg/s]', 118.65*C.lbm);
I.Pt6    = CombustorCore.ask('Total pressure Pt6 [Pa]', 78.129*C.psi);
I.Tt6    = CombustorCore.ask('Total temperature Tt6 [K]', 1983.04*C.degR);
I.M6     = CombustorCore.ask('Mach number at station 6', 0.3702);
I.A6     = CombustorCore.ask('Area A6 [m^2]', 1.549*C.ft2);
I.ri6    = CombustorCore.ask('Inner radius of core duct at station 6 [m] (book 11.9 in)', 11.9*C.in);
I.mdot16 = CombustorCore.ask('Bypass-air mass flow at station 16 [kg/s]', 109.98*C.lbm);
I.Pt16   = CombustorCore.ask('Total pressure Pt16 [Pa]', 83.391*C.psi);
I.Tt16   = CombustorCore.ask('Total temperature Tt16 [K]', 893.29*C.degR);
I.M16    = CombustorCore.ask('Mach number at station 16', 0.4725);
I.A16    = CombustorCore.ask('Area A16 [m^2]', 0.719*C.ft2);
I.mdot6A = CombustorCore.ask('Mixed flow at station 6A [kg/s]', 228.63*C.lbm);
I.Pt6A   = CombustorCore.ask('Total pressure Pt6A [Pa]', 76.859*C.psi);
I.P6A    = CombustorCore.ask('Static pressure P6A [Pa]', 68.248*C.psi);
I.Tt6A   = CombustorCore.ask('Total temperature Tt6A [K]', 1513.71*C.degR);
I.A6A    = CombustorCore.ask('Area A6A [m^2]', 2.338*C.ft2);
I.g6A    = CombustorCore.ask('Specific-heat ratio gamma at 6A', 1.336);
I.mfAB   = CombustorCore.ask('Afterburner fuel mass flow [kg/s]', 8.7033*C.lbm);
I.Pt7    = CombustorCore.ask('Target total pressure Pt7 [Pa]', 73.016*C.psi);
I.mdot7  = CombustorCore.ask('Mass flow at station 7 [kg/s]', 237.33*C.lbm);
I.A61    = CombustorCore.ask('Flameholder station area A6.1 [m^2]', 5.378*C.ft2);
I.ro     = CombustorCore.ask('Maximum afterburner outer radius ro [m] (book 15.7 in)', 15.7*C.in);

%% Composition and energy closure (from the main burner, or user input)
if isfield(R, 'main')
    phi4 = R.main.res.phi4;
    m4 = R.main.in.mdot4;
    dTmax = R.main.res.dTmax;
    fprintf('    station-4 composition and dTmax taken from the main-burner design\n');
else
    phi4 = CombustorCore.ask('Equivalence ratio at station 4 (book 0.3784)', 0.3784);
    m4 = CombustorCore.ask('Mass flow of station-4 products [kg/s]', 106.94*C.lbm);
    dTmax = CombustorCore.ask('Energy scale dTmax = fst*h/cp [K] (book about 2172)', 2172);
end
mair = I.mdot6A - m4;                                   % cooling + bypass air (book 121.69 lbm/s)
% Afterburner exit total temperature: heat addition, Eq. (9.23) with eps = 1 (complete combustion).
% (The old isentropic relation Tt6A*(Pt7/Pt6A)^((g-1)/g) is a pressure-loss relation and gave Tt7 < Tt6A,
%  so the core-stream fuel in the no-mix design became negative -> fzero sign error.)
phiAB = I.mfAB/(C.fst*I.mdot6A);                        % added equivalence ratio, as Eq. (9.90)
Tt7_est = I.Tt6A + phiAB*dTmax;                          % heat-addition estimate, K
Tt7_book_R = NaN;                                       % <-- type the Table 9.E1 Tt7 here in R (e.g. 3600); NaN = use estimate
if isnan(Tt7_book_R)
    Tt7_def = Tt7_est;
    srcTxt = 'heat-addition estimate, Tt6A + phi_AB*dTmax';
else
    Tt7_def = Tt7_book_R*C.degR;                        % book value converted from R to K
    srcTxt = sprintf('book value %.2f R x 5/9', Tt7_book_R);
end
fprintf('    Tt7 default = %.2f K  (= %.1f R)  [%s]\n', Tt7_def, Tt7_def/C.degR, srcTxt);
fprintf('    reference: Tt6A = %.2f K (%.1f R), phi_AB = %.4f, dTmax = %.1f K\n', I.Tt6A, I.Tt6A/C.degR, phiAB, dTmax);
I.Tt7 = CombustorCore.ask('Afterburner exit total temperature Tt7 [K]', Tt7_def);
if I.Tt7 <= I.Tt6A
    error('Tt7 must be above Tt6A (%.1f K) for an afterburner.', I.Tt6A);
end
fprintf('    Tt7 used = %.2f K (%.1f R)\n', I.Tt7, I.Tt7/C.degR);
RR = CombustorCore.ask('Recirculation ratio RR of the flameholder mixing layer (book 0.5)', 0.5);
thr = 0.5;                                              % ignition criterion on fuel conversion

%% Step 2: diffuser 6A -> 6.1 (Sec. 9.3.2.2; Eqs. 9.122-9.128)
fprintf('--- Step 2: diffuser 6A -> 6.1 (Eqs. 9.122-9.128) ---\n');
ro1 = I.ro;
ri1 = sqrt(ro1^2 - I.A6A/pi);
H1 = ro1 - ri1;
rm1 = (ro1 + ri1)/2;
q1 = I.Pt6A - I.P6A;
AR = I.A61/I.A6A;
etaM = CombustorCore.ask('Flat-wall diffusion efficiency eta_Dm (book 0.90)', 0.90);
GD = CombustorPlot.diffuser_grid_search(etaM, AR, 4.5);
fprintf('    GRID SEARCH (2*theta = 9 deg, 4 < L/H1 < 20, 1.5 < AR < 4, eta_Dm = %.2f):\n', etaM);
fprintf('      global optimum : AR = %.3f, L/H1 = %.2f, Am/A1 = %.3f, eta_D = %.4f\n', GD.AR_g, GD.Lr_g, GD.x_g, GD.eta_g);
if GD.valid
    fprintf('      at design AR = %.3f: best L/H1 = %.2f, Am/A1 = %.4f, eta_D = %.4f\n', AR, GD.Lr_best, GD.x_best, GD.eta_best);
    fprintf('      Eq. (9.103)/(9.104): L/H1 = %.2f, Am/A1 = %.4f, eta_D = %.4f\n', GD.Lr_an, GD.x_an, GD.eta_an);
else
    warning('Design AR = %.3f is outside 1.5-4: grid optimum not used, Eq. (9.103) applied.', AR);
end
useGrid = CombustorCore.ask('Section m area: 1 = grid-search optimum, 0 = analytic Eq. (9.103)', 1);
if useGrid == 1 && GD.valid
    Am = GD.x_best*I.A6A;
else
    Am = etaM*AR*I.A6A;                                 % Eq. (9.103)
end
rep = CombustorCore.rl(rep, 'Diffuser grid search (2theta = 9 deg, 4<L/H1<20, 1.5<AR<4, eta_Dm = %.2f): global optimum AR = %.3f, L/H1 = %.2f, Am/A1 = %.3f, eta_D = %.4f', ...
    etaM, GD.AR_g, GD.Lr_g, GD.x_g, GD.eta_g);
if useGrid == 1 && GD.valid
    usedStr = 'grid';
else
    usedStr = 'analytic';
end
rep = CombustorCore.rl(rep, 'Grid search at design AR = %.4f: best L/H1 = %.2f, Am/A1 = %.4f, eta_D = %.4f; analytic Eq. (9.103)/(9.104): L/H1 = %.2f, Am/A1 = %.4f, eta_D = %.4f; used: %s', ...
    AR, GD.Lr_best, GD.x_best, GD.eta_best, GD.Lr_an, GD.x_an, GD.eta_an, usedStr);
rim = sqrt(ro1^2 - Am/pi);
rmm = (ro1 + rim)/2;
Hm = ro1 - rim;
Lm = (rm1*H1/rmm)*((Am/I.A6A) - 1)/(2*tan(4.5*C.deg)); % Eq. (9.127)
etaC = (etaM*AR^2*(1 - (I.A6A/Am)^2) + 2*(AR*I.A6A/Am - 1))/(AR^2 - 1);   % Eq. (9.128)
ri2 = sqrt(max(ro1^2 - I.A61/pi, 0));
H2 = ro1 - ri2;
Ld = H2 - Hm;                                           % dump (tailpipe) length
Cpid = 1 - 1/AR^2;
dPq_D = Cpid*(1 - etaC);                                % Eq. (9.66)
Pt61 = I.Pt6A - dPq_D*q1;                               % Eq. (9.66)
P61 = I.P6A + etaC*Cpid*q1;                             % Eqs. (9.62)-(9.64)
q61 = Pt61 - P61;
if q61 <= 0
    error('Non-positive dynamic pressure at station 6.1: check the diffuser inputs.');
end
M61 = sqrt(2*q61/(I.g6A*P61));
T61 = I.Tt6A/(1 + (I.g6A - 1)/2*M61^2);
rho61 = P61/(C.Rp*T61);
U61 = I.mdot6A/(rho61*I.A61);                           % approach velocity U1 = U6.1
fprintf('    AR = %.3f, optimum Am = %.3f ft^2, eta_D = %.4f, Lm = %.2f mm, tailpipe Ld = %.2f mm\n', ...
    AR, Am/C.ft2, etaC, Lm*1e3, Ld*1e3);
fprintf('    station 6.1: P = %.1f kPa, M = %.4f, U1 = %.2f m/s\n', P61/1e3, M61, U61);
rep = CombustorCore.rl(rep, 'Diffuser 6A->6.1: AR = %.4f, eta_Dm = %.3f, optimum Am = %.4f ft^2, combined eta_D = %.4f', ...
    AR, etaM, Am/C.ft2, etaC);
rep = CombustorCore.rl(rep, 'Lengths: Lm = %.2f mm (%.2f in), tailpipe Ld = %.2f mm (%.2f in), rm1 = %.2f mm, rim = %.2f mm', ...
    Lm*1e3, Lm/C.in, Ld*1e3, Ld/C.in, rm1*1e3, rim*1e3);
rep = CombustorCore.rl(rep, 'Station 6.1: Pt = %.3f psi, P = %.3f psi, q = %.4f psi, M = %.4f, U1 = %.2f m/s', ...
    Pt61/C.psi, P61/C.psi, q61/C.psi, M61, U61);

%% Step 3: mixer estimate (Sec. 9.3.2.1; Eqs. 9.52-9.58)
fprintf('--- Step 3: mixer estimate (Eqs. 9.52-9.58) ---\n');
[U6, rho6, T6s, P6s] = CombustorMain.station_flow(I.Pt6, I.Tt6, I.M6, 1.30, C.Rp);
[U16, rho16, T16s, P16s] = CombustorMain.station_flow(I.Pt16, I.Tt16, I.M16, 1.40, C.Ra);   %#ok<ASGLU>
rv = U16/U6;                                            % velocity ratio r
sd = rho16/rho6;                                        % density ratio s
Cdelta = CombustorCore.ask('Shear-layer growth constant C_delta (0.25-0.45; book max 0.45)', 0.45);
dd_dx = Cdelta*CombustorAfterburner.ab_growth(rv, sd);
ri16 = sqrt(max(ro1^2 - I.A16/pi, 0));
H16 = ro1 - ri16;
Lmix_est = H16/dd_dx;                                   % length for the bypass layer to span H16
fprintf('    r = %.4f, s = %.3f, d(delta)/dx = %.5f, mixing-length estimate = %.2f m\n', rv, sd, dd_dx, Lmix_est);
rep = CombustorCore.rl(rep, 'Mixer: r = %.4f, s = %.4f, d(delta)/dx = %.5f (C_delta = %.2f), bypass height %.2f mm, length estimate %.2f m', ...
    rv, sd, dd_dx, Cdelta, H16*1e3, Lmix_est);
rep = CombustorCore.rl(rep, 'Mixer note: the book finds that complete mixing needs a much longer mixer; mixer length is an input.');

%% Step 4: vee-gutter flameholders and kinetics (Sec. 9.3.2.5; Eqs. 9.129-9.137)
fprintf('--- Step 4: vee-gutter flameholders and blowout (Eqs. 9.129-9.137) ---\n');
WH = CombustorCore.ask('Wake width ratio W/H (book 0.4; optimum 0.5)', 0.4);
B = 1.034*WH - 0.1;                                     % Eq. (9.137), half-angle 15 deg
CD = WH^2/(B*(1 - WH)^2);                               % Eq. (9.84) with Eq. (9.87)
dry = CD*B;                                             % dry loss, Eq. (9.85) with tau = 1
U2 = U61/(1 - WH);                                      % Eq. (9.133)
Ns = 4*WH*(1 - WH);                                     % from Eq. (9.134)
Nr = CombustorCore.ask('Number of vee-gutter rings (book 3)', 3);
Htot = ro1 - ri2;                                       % total flow height at station 6.1
Hch = Htot/Nr;                                          % channel height per ring
thSp = CombustorCore.ask('Flame-spread included angle [deg] (book 17)', 17);
Lsp = (Hch/2)/tan(thSp/2*C.deg);                        % gutter tip to wall
Lrec = 4*WH*Hch;                                        % recirculation length, Eq. (9.132)
ts = 4*WH*Hch/U2;                                       % mixing-layer residence time, Eq. (9.132)
[nin, nS, phiF] = CombustorAfterburner.kin_ab_comp(K, phi4, m4, mair, I.mfAB, RR);
kinAB = CombustorAfterburner.kin_design(K, nin, nS, I.Tt6A, P61, phiF, dTmax, ts, thr);   % WSR at t_s, Table 9.3
tBO_user = CombustorCore.ask('Blowout residence time t_BO [s] (0 = compute with Table 9.3)', 0);
if tBO_user > 0
    tBO = tBO_user;
else
    tBO = kinAB.tBO;
end
Hmin = U61*tBO/Ns;                                      % Eq. (9.134)
Dg = B*Hch;                                             % gutter lateral dimension D
Dmin = B*Hmin;
Nmax = floor(Htot/(10*Dmin));                           % book rule: D >= 10 D_min
if Hch < Hmin
    warning('Channel height is below H_min: use fewer rings.');
end
fprintf('    phi_AB (local) = %.4f, t_BO = %.4e s (book KINETX 8.5e-5 s)\n', phiF, tBO);
fprintf('    W/H = %.3f, B = %.4f, C_D = %.4f, dry (dPt/q1) = %.4f, H_min = %.3f mm\n', WH, B, CD, dry, Hmin*1e3);
fprintf('    %d rings: channel H = %.3f mm, D = %.3f mm, flame spread length = %.2f mm, ts/t_BO = %.2f\n', ...
    Nr, Hch*1e3, Dg*1e3, Lsp*1e3, ts/tBO);
rep = CombustorCore.rl(rep, 'Flameholders: W/H = %.3f, B = D/H = %.4f, C_D = %.4f, dry (dPt/q1) = %.4f', WH, B, CD, dry);
rep = CombustorCore.rl(rep, 'Rings: N = %d, channel H = %.3f mm (%.3f in), D = %.3f mm (%.3f in), N_max (book rule) = %d', ...
    Nr, Hch*1e3, Hch/C.in, Dg*1e3, Dg/C.in, Nmax);
rep = CombustorCore.rl(rep, 'Blowout: t_BO = %.4e s, H_min = %.3f mm (%.4f in), U1 = %.2f m/s, t_s = %.4e s, t_s/t_BO = %.2f', ...
    tBO, Hmin*1e3, Hmin/C.in, U61, ts, ts/tBO);
rep = CombustorCore.rl(rep, 'Flame spread: gutter tip to wall = %.2f mm (%.2f in) for included angle %.1f deg; recirculation length 4W = %.2f mm', ...
    Lsp*1e3, Lsp/C.in, thSp, Lrec*1e3);

%% Step 5: total pressure loss and station 7 (Eqs. 9.83-9.86, 9.121)
fprintf('--- Step 5: total pressure loss and station 7 (Eqs. 9.83-9.86) ---\n');
tau_AB = I.Tt7/I.Tt6A;                                  % tau_AB = Tt7/Tt6.1
dPq_wet = (tau_AB - 1) + CD*B;                          % Eq. (9.85), wet
Pt7_wet = Pt61 - q61*dPq_wet;
Pt7_dry = Pt61 - q61*dry;
fprintf('    Pt7 wet = %.3f psi (target %.3f), dry = %.3f psi\n', Pt7_wet/C.psi, I.Pt7/C.psi, Pt7_dry/C.psi);
rep = CombustorCore.rl(rep, 'Pt7: wet = %.3f psi (target %.3f psi), dry = %.3f psi, tau_AB = Tt7/Tt6.1 = %.4f', ...
    Pt7_wet/C.psi, I.Pt7/C.psi, Pt7_dry/C.psi, tau_AB);
Rp = C.Rp;
g7 = 1.30;
tgt = I.mdot7*sqrt(Rp*I.Tt7)/(I.A61*Pt7_wet);
fM = @(Mx) sqrt(g7)*Mx*(1 + (g7 - 1)/2*Mx^2)^(-(g7 + 1)/(2*(g7 - 1))) - tgt;
M7 = fzero(fM, [1e-4 0.999]);                           % subsonic root, corrected station 7
T7 = I.Tt7/(1 + (g7 - 1)/2*M7^2);
P7 = Pt7_wet/(1 + (g7 - 1)/2*M7^2)^(g7/(g7 - 1));
U7 = M7*sqrt(g7*Rp*T7);
AovAs = (1/M7)*((2/(g7 + 1))*(1 + (g7 - 1)/2*M7^2))^((g7 + 1)/(2*(g7 - 1)));
Astar = I.A61/AovAs;
Ithr = P7*I.A61*(1 + g7*M7^2);                          % stream thrust at station 7
rep = CombustorCore.rl(rep, 'Station 7 (corrected): M = %.4f, P = %.3f psi, U = %.2f m/s, A* = %.4f ft^2, stream thrust = %.1f kN', ...
    M7, P7/C.psi, U7, Astar/C.ft2, Ithr/1e3);
fprintf('    station 7: M = %.4f, P = %.2f psi, U = %.1f m/s\n', M7, P7/C.psi, U7);

%% Alternate no-mix afterburner (Sec. 9.4.2.6)
fprintf('--- Step 6: alternate no-mix afterburner (Sec. 9.4.2.6) ---\n');
N = [];
if CombustorCore.ask('Evaluate the alternate no-mix afterburner? (1 = yes, 0 = no)', 1) == 1
    SN = struct('Am', Am, 'etaD', etaM, 'ro1', ro1, 'rim', rim, 'U6', U6, 'U16', U16, 'P6', P6s, 'P16', P16s, ...
        'm4', m4, 'phi4', phi4, 'dTmax', dTmax, 'RR', RR, 'phiMix', phiF, 'mfMix', I.mfAB, ...
        'WH', CombustorCore.ask('No-mix wake width ratio W/H (optimum 0.5)', 0.5));
    N = CombustorAfterburner.nomix_ab(I, K, SN);
    rep = [rep, N.rep];
end

%% WSR state sweep (Fig. 9.8 / 9.10 style) for the afterburner
taus = logspace(-7, -3, 13);
S = CombustorAfterburner.kin_struct(K, nin, I.Tt6A, P61, phiF, dTmax);
[sweep_eps, sweep_T] = CombustorAfterburner.kin_sweep(S, nS, taus);

%% geometry, x = 0 at station 6A (mixer entry)
Lduct = CombustorCore.ask('Upstream ducting length from station 6/16 to 6A [m] (book 12 in)', 12*C.in);
Lmixer = CombustorCore.ask('Mixer length between 6A and diffuser entry [m] (0 = none)', 0);
x6 = Lmixer + Lm + Ld;                                  % station 6.1
xend = x6 + Lsp;
rk = ri2 + ((1:Nr) - 0.5)*Hch;                          % radial centres of the vee-gutter rings
xtip = x6 + (Dg/2)/tan(15*C.deg);                       % gutter trailing edge (half-angle 15 deg)
rsplit = sqrt(I.ri6^2 + I.A6/pi);                       % core/bypass splitter radius
G.outer = [-Lduct ro1; xend ro1];                       % outer wall
G.core_inner = [-Lduct I.ri6; 0 ri1];                   % core-duct inner wall
G.inner = [0 ri1; Lmixer ri1; Lmixer + Lm rim; Lmixer + Lm 0; x6 0];   % centre body + dump
G.bypass_split = [-Lduct rsplit; 0 rsplit];             % core / bypass splitter
G.gutters = zeros(0, 2);
G.flame = zeros(0, 2);
G.spray = zeros(0, 2);
for k = 1:Nr
    yc = rk(k);
    G.gutters = [G.gutters; xtip yc - Dg/2; x6 yc; xtip yc + Dg/2; NaN NaN];   % apex (x6) points upstream, open side faces downstream   %#ok<AGROW>
    G.flame = [G.flame; xtip yc + Dg/2; xend yc + Hch/2; NaN NaN; xtip yc - Dg/2; xend yc - Hch/2; NaN NaN];   % flame spreads from the trailing edge %#ok<AGROW>
    G.spray = [G.spray; x6 - 0.02*Lm yc]; %#ok<AGROW>
end
G.station_pts = [0 ro1; Lmixer + Lm ro1; x6 ro1];      % stations 6A, m, 6.1
G.x6 = x6;
G.xend = xend;
G.xtip = xtip;
if ~isempty(N)
    xm = Lmixer + Lm;
    G.nm_slip = [-Lduct rsplit; xm N.rslip];
    G.nm_gutters = zeros(0, 2);
    for s = 1:2
        for k = 1:N.Nv(s)
            if s == 1
                yc = rim + (k - 0.5)*N.Hch(s);
            else
                yc = N.rslip + (k - 0.5)*N.Hch(s);
            end
            xt = xm + (N.D(s)/2)/tan(15*C.deg);
            G.nm_gutters = [G.nm_gutters; xt yc - N.D(s)/2; xm yc; xt yc + N.D(s)/2; NaN NaN];   %#ok<AGROW>
        end
    end
end
A.geo = CombustorAfterburner.mm_struct(G);

%% pack results
A.in = I;
A.res = struct('AR', AR, 'Am', Am, 'A6A', I.A6A, 'Lm', Lm, 'Ld', Ld, 'etaM', etaM, 'etaC', etaC, ...
    'Pt61', Pt61, 'P61', P61, 'q61', q61, 'M61', M61, 'T61', T61, 'U61', U61, 'U2', U2, ...
    'rv', rv, 'sd', sd, 'dd_dx', dd_dx, 'Lmix_est', Lmix_est, 'Cdelta', Cdelta, ...
    'WH', WH, 'B', B, 'CD', CD, 'dry', dry, 'tBO', tBO, 'Hmin', Hmin, 'Nr', Nr, 'Htot', Htot, ...
    'Hch', Hch, 'Dg', Dg, 'Nmax', Nmax, 'Lsp', Lsp, 'Lrec', Lrec, 'ts', ts, ...
    'Pt7_wet', Pt7_wet, 'Pt7_dry', Pt7_dry, 'M7', M7, 'P7', P7, 'U7', U7, 'Astar', Astar, ...
    'thrust', Ithr, 'phiF', phiF, 'dTmax', dTmax, 'ro1', ro1, 'ri1', ri1, 'rim', rim, ...
    'ri2', ri2, 'H2', H2, 'Hm', Hm, 'rm1', rm1, 'rmm', rmm, 'ri16', ri16, 'H16', H16, ...
    'tau_AB', tau_AB, 'dPq_wet', dPq_wet, 'Lduct', Lduct, 'Lmixer', Lmixer, ...
    'x6', x6, 'xend', xend, 'Ltotal', Lduct + Lmixer + Lm + Ld + Lsp, 'rsplit', rsplit);
A.kin = kinAB;
A.grid = GD;
A.nomix = N;
A.sweep = struct('tau', taus, 'eps', sweep_eps, 'T', sweep_T);
A.comp = struct('nin', nin, 'nS', nS);
A.rep = rep;
rep = CombustorCore.rl(rep, 'Total afterburner axial length (ducts + mixer + diffuser + tailpipe + flame zone) = %.2f mm (%.2f in)', ...
    A.res.Ltotal*1e3, A.res.Ltotal/C.in);
A.rep = rep;
end

%% ======================================================================
%%  WSR KINETICS:  Eq. (9.19) with the Table 9.3 mechanism
%% ======================================================================


function K = kin_mechanism()
% Table 9.3, Kollrack 30-step pyrolysis mechanism for C12H23 (Ref. 5).
% Each row: reaction, B (log10 of pre-exponential), N (temperature exponent),
% Tact (activation temperature), with k = 10^B * T^N * exp(-Tact/T) in SI
% units (kmol, m^3, K, s). M = third body. Only forward rates are tabulated.
K.sp = {'C12H23','O2','OH','C2H4','O','C2H3','H2','H','H2O','CO','CO2', ...
        'HO2','CH3','CH2O','HCO','N2','NO','N','NO2','C2H2','CH4'};
rx = {
 'C12H23 + O2 => 5 C2H4 + C2H3 + O2',   4.48,  1.5,  7900
 'C12H23 + OH => 6 C2H4 + O',           7.30,  1.0,  4500
 'C2H4 + H => C2H3 + H2',               10.48, 0.0,  9500
 'H + H + M => H2 + M',                 12.30, -1.0, 0
 'O + O + M => O2 + M',                 11.00, -1.0, 0
 'H + OH + M => H2O + M',               13.85, -1.0, 0
 'H + O2 => OH + O',                    11.35, 0.0,  8400
 'O + H2 => OH + H',                    10.24, 0.0,  4730
 'CO + OH => CO2 + H',                  -14.75, 7.0, -7000
 'H + H2O => OH + H2',                  10.92, 0.0,  10050
 'CH3 + O2 => CH2O + OH',               9.00,  0.0,  4000
 'HO2 + M => H + O2 + M',               12.32, 0.0,  23000
 'HO2 + H => OH + OH',                  9.89,  0.0,  950
 'CH2O + OH => H2O + HCO',              10.90, 0.0,  2120
 'O + H2O => OH + OH',                  10.76, 0.0,  9000
 'N2 + O => NO + N',                    9.00,  0.0,  25000
 'N + O2 => NO + O',                    5.00,  1.0,  2000
 'N + OH => NO + H',                    9.00,  0.0,  0
 'HCO + O2 => HO2 + CO',                10.48, 0.0,  7000
 'HCO + OH => H2O + CO',                10.30, 0.0,  0
 'C2H4 + OH => C2H3 + H2O',             9.78,  0.0,  1750
 'CH2O + HO2 => HCO + OH + OH',         9.00,  0.0,  4500
 'C2H2 + HO2 => HCO + CH2O',            9.30,  0.0,  5500
 'C2H3 + O2 => C2H2 + HO2',             9.23,  0.0,  5000
 'NO + HO2 => NO2 + OH',                3.00,  1.0,  0
 'C2H4 + O => CH3 + HCO',               9.93,  0.0,  1500
 'C2H4 + HO2 => CH3 + HCO + OH',        9.90,  0.0,  5000
 'H2 + CH3 => CH4 + H',                 7.00,  -1.5, 7140
 'C2H2 + OH => CH3 + CO',               8.20,  0.0,  2500
 'CH3 + O => CH2O + H',                 11.11, 0.0,  1000};
NR = size(rx, 1);
NS = numel(K.sp);
K.NR = NR;
K.NS = NS;
K.Nu = zeros(NS, NR);                                   % net stoichiometry nu''-nu'
K.ridx = cell(NR, 1);
K.rcoef = cell(NR, 1);
K.tb = false(NR, 1);
K.kB = zeros(NR, 1);
K.kN = zeros(NR, 1);
K.kTa = zeros(NR, 1);
for j = 1:NR
    parts = strsplit(rx{j, 1}, '=>');
    [ri, rc, hasM] = CombustorAfterburner.parse_side(parts{1}, K.sp);
    [pidx, pc, ~] = CombustorAfterburner.parse_side(parts{2}, K.sp);
    K.ridx{j} = ri;
    K.rcoef{j} = rc;
    K.tb(j) = hasM;
    for q = 1:numel(ri)
        K.Nu(ri(q), j) = K.Nu(ri(q), j) - rc(q);
    end
    for q = 1:numel(pidx)
        K.Nu(pidx(q), j) = K.Nu(pidx(q), j) + pc(q);
    end
    K.kB(j) = rx{j, 2};
    K.kN(j) = rx{j, 3};
    K.kTa(j) = rx{j, 4};
end
end



function [idx, cf, hasM] = parse_side(str, sp)
% parse one side of a reaction string: species with optional coefficient
tok = strtrim(strsplit(str, '+'));
idx = zeros(0, 1);
cf = zeros(0, 1);
hasM = false;
for t = 1:numel(tok)
    w = strtrim(tok{t});
    c = 1;
    m = regexp(w, '^(\d+)\s+(\S+)$', 'tokens', 'once');
    if ~isempty(m)
        c = str2double(m{1});
        w = m{2};
    end
    if strcmp(w, 'M')
        hasM = true;
        continue
    end
    k = find(strcmp(sp, w), 1);
    if isempty(k)
        error('Unknown species "%s" in the mechanism.', w);
    end
    idx(end + 1, 1) = k;                                %#ok<AGROW>
    cf(end + 1, 1) = c;                                 %#ok<AGROW>
end
end



function k = sidx(K, name)
k = find(strcmp(K.sp, name), 1);
end



function [n, mass] = kin_fresh_comp(K, phi)
% fresh fuel + air, mass-specific mole numbers n (kmol/kg); basis 1 kmol fuel
C = CombustorCore.consts();
a = C.x + C.y/4;                                        % O2 per fuel molecule, Eq. (9.1)
airmol = a/(0.21*phi);                                  % kmol air per kmol fuel, Eq. (9.4)
mass = C.MF + airmol*C.Mair;                            % kg mixture per kmol fuel
n = zeros(K.NS, 1);
n(1) = 1/mass;
n(CombustorAfterburner.sidx(K, 'O2')) = airmol*0.21/mass;
n(CombustorAfterburner.sidx(K, 'N2')) = airmol*0.79/mass;
end



function n = kin_burned_comp(K, phi)
% complete-combustion products of a lean mixture, Eq. (9.20) basis
C = CombustorCore.consts();
[n, mass] = CombustorAfterburner.kin_fresh_comp(K, phi);
a = C.x + C.y/4;
airmol = a/(0.21*phi);
n(1) = 0;
n(CombustorAfterburner.sidx(K, 'O2')) = (airmol*0.21 - a)/mass;
n(CombustorAfterburner.sidx(K, 'CO2')) = C.x/mass;
n(CombustorAfterburner.sidx(K, 'H2O')) = (C.y/2)/mass;
n(CombustorAfterburner.sidx(K, 'N2')) = airmol*0.79/mass;
end



function n = kin_burnout(K, n)
% burn all fuel the local oxygen allows (lean mixture)
C = CombustorCore.consts();
a = C.x + C.y/4;
iO2 = CombustorAfterburner.sidx(K, 'O2');
b = min(n(1), n(iO2)/a);
n(1) = n(1) - b;
n(iO2) = n(iO2) - a*b;
n(CombustorAfterburner.sidx(K, 'CO2')) = n(CombustorAfterburner.sidx(K, 'CO2')) + C.x*b;
n(CombustorAfterburner.sidx(K, 'H2O')) = n(CombustorAfterburner.sidx(K, 'H2O')) + (C.y/2)*b;
end



function n = kin_hot_start(K, n)
% small radical seed so the ignited branch can be reached (book: ignition source)
n(CombustorAfterburner.sidx(K, 'H')) = n(CombustorAfterburner.sidx(K, 'H')) + 1e-7;
n(CombustorAfterburner.sidx(K, 'OH')) = n(CombustorAfterburner.sidx(K, 'OH')) + 1e-7;
n(CombustorAfterburner.sidx(K, 'O')) = n(CombustorAfterburner.sidx(K, 'O')) + 1e-8;
end



function [nin, nstart, phiF] = kin_ab_comp(K, phi4, m4, mair, mfAB, RR)
% afterburner WSR inlet: station-4 products + cooling/bypass air + fuel, with
% recirculation ratio RR (Sec. 9.3.2.5, Sec. 9.4.2.3)
C = CombustorCore.consts();
n4 = CombustorAfterburner.kin_burned_comp(K, phi4);                          % station-4 products per kg
nair = zeros(K.NS, 1);
nair(CombustorAfterburner.sidx(K, 'O2')) = 0.21/C.Mair;
nair(CombustorAfterburner.sidx(K, 'N2')) = 0.79/C.Mair;
napp = (m4*n4 + mair*nair)/(m4 + mair);                 % approach gas per kg
f = mfAB/(m4 + mair + mfAB);                            % afterburner fuel mass fraction
nfresh = (1 - f)*napp;
nfresh(1) = f/C.MF;
phiF = nfresh(1)*(C.x + C.y/4)/nfresh(CombustorAfterburner.sidx(K, 'O2'));   % local equivalence ratio, Eq. (9.4)
nhot = CombustorAfterburner.kin_burnout(K, nfresh);                          % fully burned fresh mixture
nin = (nfresh + RR*nhot)/(1 + RR);                      % recirculated gases
nstart = CombustorAfterburner.kin_hot_start(K, CombustorAfterburner.kin_burnout(K, nin));         % ignited starting state
end



function S = kin_struct(K, nin, Tin, P, phi, dTmax)
S.NS = K.NS;
S.NR = K.NR;
S.Nu = K.Nu;
S.ridx = K.ridx;
S.rcoef = K.rcoef;
S.tb = K.tb;
S.kB = K.kB;
S.kN = K.kN;
S.kTa = K.kTa;
S.nin = nin;
S.Tin = Tin;
S.P = P;
S.phi = phi;
S.dTmax = dTmax;
S.iF = 1;
S.nF0 = nin(1);
S.Ru = 8314.46;
S.tau = 1e-5;
end



function dn = kin_rhs(~, n, S)
% Right-hand side of the WSR species equations, Eq. (9.19), in pseudo-time form:
%   dn_i/dt = (1/rho) sum_j nu_ij R_j - (n_i - n_i*)/tau,   tau = rho V / mdot
%   R_j = k_j prod_k (rho n_k)^(reactant order) * [M]   (third body)
%   k_j = 10^B T^N exp(-Tact/T)  (Table 9.3)
%   T from the linear energy relation Eq. (9.23): T = Tin + eps*phi*dTmax,
%   with eps = 1 - n_fuel/n_fuel,in (fuel conversion).
n = max(n, 0);
eps_ = 1 - n(S.iF)/S.nF0;
eps_ = min(max(eps_, 0), 1);
T = S.Tin + eps_*S.phi*S.dTmax;
rho = S.P/(S.Ru*T*sum(n));                              % ideal gas, mass-specific n
c = rho*n;                                              % concentrations, kmol/m^3
Ctot = S.P/(S.Ru*T);                                    % [M]: total concentration
w = zeros(S.NS, 1);
for j = 1:S.NR
    rj = 10^S.kB(j)*T^S.kN(j)*exp(-S.kTa(j)/T);
    id = S.ridx{j};
    cf = S.rcoef{j};
    for q = 1:numel(id)
        rj = rj*c(id(q))^cf(q);
    end
    if S.tb(j)
        rj = rj*Ctot;
    end
    w = w + S.Nu(:, j)*rj;
end
dn = w/rho - (n - S.nin)/S.tau;
end



function n = kin_steady(S, n0, tend)
% integrate the WSR equations in pseudo-time to a stationary state
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-14);
[~, y] = ode15s(@(t, nn) CombustorAfterburner.kin_rhs(t, nn, S), [0 tend], n0, opts);
n = y(end, :)';
end



function lit = kin_lit(S, tau, nstart, thr)
% true if the ignited state survives at residence time tau
S.tau = tau;
n = CombustorAfterburner.kin_steady(S, nstart, 40*tau);
lit = (1 - n(1)/S.nF0) > thr;
end



function tBO = kin_blowout(S, nstart, thr)
% blowout residence time: smallest tau for which the ignited WSR state survives
% (bisection in log tau), the same idea as KINETX
lo = 1e-7;
hi = 1e-2;
if CombustorAfterburner.kin_lit(S, lo, nstart, thr)
    tBO = lo;
    warning('Flame survives at the smallest residence time tested (1e-7 s).');
    return
end
if ~CombustorAfterburner.kin_lit(S, hi, nstart, thr)
    tBO = NaN;
    warning('No stable ignited solution up to 10 ms.');
    return
end
for it = 1:24
    mid = sqrt(lo*hi);
    if CombustorAfterburner.kin_lit(S, mid, nstart, thr)
        hi = mid;
    else
        lo = mid;
    end
    if hi/lo < 1.02
        break
    end
end
tBO = sqrt(lo*hi);
end



function [eps_v, T_v] = kin_sweep(S, nstart, taus)
% stationary WSR states versus residence time, continued from the ignited state
eps_v = zeros(numel(taus), 1);
T_v = zeros(numel(taus), 1);
n = nstart;
for i = 1:numel(taus)
    S.tau = taus(i);
    n = CombustorAfterburner.kin_steady(S, n, 40*taus(i));
    eps_v(i) = min(max(1 - n(1)/S.nF0, 0), 1);
    T_v(i) = S.Tin + eps_v(i)*S.phi*S.dTmax;
end
end



function out = kin_design(K, nin, nstart, Tin, P, phi, dTmax, tau, thr)
% WSR stationary state at the design residence time, plus the blowout time
S = CombustorAfterburner.kin_struct(K, nin, Tin, P, phi, dTmax);
S.tau = tau;
n = CombustorAfterburner.kin_steady(S, nstart, 40*tau);
out.tau = tau;
out.eps = min(max(1 - n(1)/S.nF0, 0), 1);
out.T = Tin + out.eps*phi*dTmax;
out.x = n/sum(n);                                       % mole fractions
out.names = K.sp;
out.tBO = CombustorAfterburner.kin_blowout(S, nstart, thr);
end

%% ======================================================================
%%  OUTPUT: geometry, figures, files
%% ======================================================================


function G = mm_struct(G)
% convert geometry from metres to millimetres (polylines and scalars)
f = fieldnames(G);
for i = 1:numel(f)
    v = G.(f{i});
    if isnumeric(v)
        G.(f{i}) = 1e3*v;
    end
end
end

%% ======================================================================
%%  FIGURE HELPERS  (every figure gets its own, non-overlapping window,
%%  a fixed size, and is also saved as a PNG in .\Combustor_Figures)
%% ======================================================================


function N = nomix_ab(I, K, S)
% core and fan streams co-flow through the diffuser separated by a slip surface;
% static pressure is equal in both streams, so Eq. (9.64) gives the same dP in each
q1c = I.Pt6 - S.P6;                                     % core dynamic pressure at entry
q1f = I.Pt16 - S.P16;                                   % fan dynamic pressure at entry
Am = S.Am;
if I.A6 + I.A16 >= Am
    error('Section-m area is not larger than A6 + A16: no-mix split impossible.');
end
fa = @(a) q1c*(1 - (I.A6/(a*Am))^2) - q1f*(1 - (I.A16/((1 - a)*Am))^2);
alpha = fzero(fa, [1.0001*I.A6/Am, 1 - 1.0001*I.A16/Am]);
Amc = alpha*Am;  Amf = (1 - alpha)*Am;
ARc = Amc/I.A6;  ARf = Amf/I.A16;
dPm = S.etaD*q1c*(1 - 1/ARc^2);                         % Eq. (9.64)
Pm = S.P6 + dPm;
rslip = sqrt(S.rim^2 + Amc/pi);                         % slip-surface radius, Eq. (9.122)
Hs = [rslip - S.rim, S.ro1 - rslip];                    % radial heights [core fan]
Um = [S.U6*I.A6/Amc, S.U16*I.A16/Amf];                  % continuity
Tin = [I.Tt6, I.Tt16];
% fuel needed per stream for Tt7 (linear Eq. (9.23), calibrated on the mixed design)
kcal = S.phiMix/((I.Tt7 - I.Tt6A)/S.dTmax);
phis = kcal*(I.Tt7 - Tin)/S.dTmax;
m4s = [S.m4, 0];  mairs = [I.mdot6 - S.m4, I.mdot16];
mf = zeros(1, 2); tBO = zeros(1, 2); phiF = zeros(1, 2);
for k = 1:2
    if phis(k) <= 0
        error('No-mix stream %d: Tt7 (%.0f K) is not above the stream inlet temperature (%.0f K).', k, I.Tt7, Tin(k));
    end
    mf(k) = fzero(@(x) CombustorAfterburner.nm_phi(K, S, m4s(k), mairs(k), x) - phis(k), [1e-6, 2*mairs(k) + 1]);
    [nin, nS, phiF(k)] = CombustorAfterburner.kin_ab_comp(K, S.phi4, m4s(k), mairs(k), mf(k), S.RR);
    kd = CombustorAfterburner.kin_design(K, nin, nS, Tin(k), Pm, phiF(k), S.dTmax, Hs(k)/Um(k), 0.5);
    tBO(k) = kd.tBO;
end
WH = S.WH;
B = 1.034*WH - 0.1;                                     % Eq. (9.137)
Ns = 4*WH*(1 - WH);
Hmin = Um.*tBO/Ns;                                      % Eq. (9.134)/(9.135)
Nmax = floor(Hs./(10*Hmin));                            % book rule, 10x margin
Nv = max(1, Nmax);
Hch = Hs./Nv;
D = B*Hch;
ts = 4*WH*Hch./(Um/(1 - WH));
Dspoke = B*10*Hmin(2);                                  % fan-stream spoke width for ts = 10 t_BO
N = struct('alpha', alpha, 'Amc', Amc, 'Amf', Amf, 'ARc', ARc, 'ARf', ARf, 'dPm', dPm, 'Pm', Pm, ...
    'rslip', rslip, 'Hs', Hs, 'Um', Um, 'phis', phis, 'phiF', phiF, 'mf', mf, 'mf_tot', sum(mf), ...
    'mf_incr', sum(mf)/S.mfMix - 1, 'tBO', tBO, 'Hmin', Hmin, 'Nmax', Nmax, 'Nv', Nv, 'Hch', Hch, ...
    'D', D, 'ts', ts, 'ts_ratio', ts./tBO, 'B', B, 'WH', WH, 'Dspoke', Dspoke, 'q1c', q1c, 'q1f', q1f);
C = CombustorCore.consts();
fprintf('    NO-MIX: core area fraction alpha = %.4f, A_m,core = %.4f m^2, A_m,fan = %.4f m^2\n', alpha, Amc, Amf);
fprintf('            P_m = %.3f psi, slip radius = %.2f mm, heights core/fan = %.2f / %.2f mm\n', Pm/C.psi, rslip*1e3, Hs(1)*1e3, Hs(2)*1e3);
fprintf('            U_m core/fan = %.2f / %.2f m/s, t_BO core/fan = %.3e / %.3e s\n', Um(1), Um(2), tBO(1), tBO(2));
fprintf('            fuel core/fan = %.4f / %.4f kg/s, total = %.4f kg/s (%+.1f %% vs mixed %.4f kg/s)\n', mf(1), mf(2), sum(mf), 100*N.mf_incr, S.mfMix);
fprintf('            H_min core/fan = %.3f / %.3f mm, N_max = %d / %d, D = %.3f / %.3f mm, t_s/t_BO = %.2f / %.2f\n', ...
    Hmin(1)*1e3, Hmin(2)*1e3, Nmax(1), Nmax(2), D(1)*1e3, D(2)*1e3, N.ts_ratio(1), N.ts_ratio(2));
fprintf('            fan spoke width for t_s = 10 t_BO: D = %.3f mm\n', Dspoke*1e3);
rp = {};
rp = CombustorCore.rl(rp, 'No-mix (Sec. 9.4.2.6): q1 core/fan = %.4f / %.4f psi, core area fraction alpha = %.4f, AR core/fan = %.4f / %.4f', q1c/C.psi, q1f/C.psi, alpha, ARc, ARf);
rp = CombustorCore.rl(rp, 'No-mix: A_m core = %.4f m^2 (%.3f ft^2), A_m fan = %.4f m^2 (%.4f ft^2), P_m = %.3f psi, slip radius = %.2f mm', Amc, Amc/C.ft2, Amf, Amf/C.ft2, Pm/C.psi, rslip*1e3);
rp = CombustorCore.rl(rp, 'No-mix: radial heights core/fan = %.2f / %.2f mm, U_m core/fan = %.2f / %.2f m/s', Hs(1)*1e3, Hs(2)*1e3, Um(1), Um(2));
rp = CombustorCore.rl(rp, 'No-mix: phi core/fan = %.4f / %.4f, fuel core/fan = %.4f / %.4f kg/s, total = %.4f kg/s (%+.2f %% vs mixed design %.4f kg/s)', phiF(1), phiF(2), mf(1), mf(2), sum(mf), 100*N.mf_incr, S.mfMix);
rp = CombustorCore.rl(rp, 'No-mix: t_BO core/fan = %.4e / %.4e s, H_min = %.3f / %.3f mm, N_max (10x rule) = %d / %d', tBO(1), tBO(2), Hmin(1)*1e3, Hmin(2)*1e3, Nmax(1), Nmax(2));
rp = CombustorCore.rl(rp, 'No-mix: W/H = %.2f, B = %.4f, vee-gutter D core/fan = %.3f / %.3f mm, t_s = %.4e / %.4e s, t_s/t_BO = %.2f / %.2f', WH, B, D(1)*1e3, D(2)*1e3, ts(1), ts(2), N.ts_ratio(1), N.ts_ratio(2));
rp = CombustorCore.rl(rp, 'No-mix: fan-stream spoke width for t_s = 10 t_BO: D = %.3f mm (spokes need matching core-side blockage compensation)', Dspoke*1e3);
N.rep = rp;
end



function p = nm_phi(K, S, m4, mair, mf)
[~, ~, p] = CombustorAfterburner.kin_ab_comp(K, S.phi4, m4, mair, mf, S.RR);
end


    end
end
