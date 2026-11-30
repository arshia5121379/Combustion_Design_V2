classdef CombustorPlot
    methods (Static)

function fh = newfig(name, w, h)
% new figure with a fixed size; windows are staggered so they never sit on top of each other
persistent n
if isempty(n)
    n = 0;
end
n = n + 1;
sc = get(0, 'ScreenSize');
w = min(w, sc(3) - 60);
h = min(h, sc(4) - 120);
off = 28*mod(n - 1, 8);
fh = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', ...
    'Position', [30 + off, max(40, sc(4) - h - 90 - off), w, h]);
set(fh, 'DefaultAxesFontSize', 10);
end



function savepng(fh, fname)
% saves the figure as PNG with a side panel listing all inputs / calculated variables
d = 'Combustor_Figures';
if ~exist(d, 'dir')
    mkdir(d);
end
undo = @() [];
try
    drawnow;
    set(fh, 'InvertHardcopy', 'off');
    undo = CombustorPlot.add_props_panel(fh, fname);
    print(fh, fullfile(d, fname), '-dpng', '-r200');
catch
    warning('Could not save figure %s.png', fname);
end
try
    undo();
catch
end
end



function out = prop_store(R)
% keeps the design results so every figure can print them
persistent S
if nargin > 0
    S = R;
end
out = S;
end



function undo = add_props_panel(fh, fname)
undo = @() [];
R = CombustorPlot.prop_store();
if isempty(R)
    return
end
isAB = ~isempty(regexp(fname, '(^ab_|_ab_|E12)', 'once'));
L = CombustorPlot.prop_lines(R, isAB);
if isempty(L)
    return
end
set(fh, 'Units', 'pixels');
pos = get(fh, 'Position');
nPer = max(20, floor(pos(4)/12));
nCol = ceil(numel(L)/nPer);
extra = nCol*150/pos(3);
axs = [findobj(fh, 'Type', 'axes'); findobj(fh, 'Type', 'colorbar')];
oldP = cell(numel(axs), 1);
for i = 1:numel(axs)
    oldP{i} = get(axs(i), 'Position');
    p = oldP{i};
    set(axs(i), 'Position', [p(1)/(1 + extra), p(2), p(3)/(1 + extra), p(4)]);
end
tb = gobjects(nCol, 1);
for c = 1:nCol
    seg = L((c - 1)*nPer + 1 : min(c*nPer, numel(L)));
    x0 = 1/(1 + extra) + (c - 1)*(extra/(1 + extra))/nCol;
    tb(c) = annotation(fh, 'textbox', [x0, 0.01, (extra/(1 + extra))/nCol, 0.98], 'String', seg, ...
        'FontName', 'Courier', 'FontSize', 6, 'Interpreter', 'none', 'EdgeColor', 'none', ...
        'VerticalAlignment', 'top', 'FitBoxToText', 'off');
end
set(fh, 'PaperUnits', 'inches', 'PaperPositionMode', 'auto');
pp = get(fh, 'PaperPosition');
npp = [0, 0, pp(3)*(1 + extra), pp(4)];
set(fh, 'PaperPositionMode', 'manual', 'PaperSize', [npp(3), npp(4)], 'PaperPosition', npp);
undo = @() CombustorPlot.restore_panel(fh, axs, oldP, tb);
end



function restore_panel(fh, axs, oldP, tb)
for i = 1:numel(axs)
    if isgraphics(axs(i))
        set(axs(i), 'Position', oldP{i});
    end
end
delete(tb(isgraphics(tb)));
set(fh, 'PaperPositionMode', 'auto');
end



function L = prop_lines(R, isAB)
% every scalar input / result of the selected burner as 'name = value' lines
L = {};
if isAB && isfield(R, 'ab')
    X = R.ab; tag = 'AFTERBURNER';
elseif ~isAB && isfield(R, 'main')
    X = R.main; tag = 'MAIN BURNER';
else
    return
end
L{end+1} = sprintf('%s  (SI units: m, m^2, Pa, K, kg/s, s)', tag);
L{end+1} = '--- INPUTS ---';
L = [L, CombustorPlot.flat_props(X.in, '')];
L{end+1} = '--- CALCULATED ---';
L = [L, CombustorPlot.flat_props(X.res, '')];
if isAB
    if isfield(X, 'grid') && ~isempty(X.grid)
        L{end+1} = '--- DIFFUSER GRID ---';
        L = [L, CombustorPlot.flat_props(X.grid, 'gs.')];
    end
    if isfield(X, 'nomix') && ~isempty(X.nomix)
        L{end+1} = '--- NO-MIX DESIGN ---';
        L = [L, CombustorPlot.flat_props(X.nomix, 'nm.')];
    end
else
    L{end+1} = '--- SECONDARY HOLES ---';
    L = [L, CombustorPlot.flat_props(X.holes_sec, 'sec.')];
    L{end+1} = '--- DILUTION HOLES ---';
    L = [L, CombustorPlot.flat_props(X.holes_dil, 'dil.')];
end
if isfield(X, 'kin') && isstruct(X.kin)
    L{end+1} = '--- KINETICS ---';
    L = [L, CombustorPlot.flat_props(X.kin, 'kin.')];
end
end



function L = flat_props(S, pre)
L = {};
f = fieldnames(S);
for i = 1:numel(f)
    v = S.(f{i});
    nm = [pre f{i}];
    if isstruct(v)
        L = [L, CombustorPlot.flat_props(v, [nm '.'])];      %#ok<AGROW>
    elseif isnumeric(v) && ~isempty(v) && numel(v) <= 4
        s = sprintf('%.5g ', v);
        L{end+1} = sprintf('%-13s= %s', nm(1:min(end, 13)), strtrim(s));   %#ok<AGROW>
    end
end
end



function ax = subax(nr, nc, k)
% subplot with generous, fixed margins so titles / labels / ticks never collide
col = mod(k - 1, nc);
row = floor((k - 1)/nc);
mL = 0.09; mR = 0.04; mB = 0.13; mT = 0.08; gx = 0.09; gy = 0.17;
w = (1 - mL - mR - (nc - 1)*gx)/nc;
h = (1 - mB - mT - (nr - 1)*gy)/nr;
ax = axes('Position', [mL + col*(w + gx), 1 - mT - (row + 1)*h - row*gy, w, h]);
box on;
end



function arrow2d(x1, y1, x2, y2, hs, col, lw)
% straight arrow with a filled head (hs = head length in data units)
d = [x2 - x1, y2 - y1];
L = hypot(d(1), d(2));
if L < eps
    return
end
d = d/L;
nv = [-d(2), d(1)];
hs = min(hs, 0.45*L);
xb = x2 - hs*d(1);
yb = y2 - hs*d(2);
plot([x1 xb], [y1 yb], '-', 'Color', col, 'LineWidth', lw);
fill([x2, xb + 0.35*hs*nv(1), xb - 0.35*hs*nv(1)], ...
     [y2, yb + 0.35*hs*nv(2), yb - 0.35*hs*nv(2)], col, 'EdgeColor', col);
end



function dim_h(xa, xb, y, lab, hs)
% horizontal dimension line with arrow heads and a label sitting on the line
c = [0.15 0.15 0.15];
xm = 0.5*(xa + xb);
CombustorPlot.arrow2d(xm, y, xa, y, hs, c, 0.8);
CombustorPlot.arrow2d(xm, y, xb, y, hs, c, 0.8);
if ~isempty(lab)
    text(xm, y, lab, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'BackgroundColor', 'w', 'Margin', 1, 'FontSize', 9);
end
end



function dim_v(x, ya, yb, lab, hs)
% vertical dimension line with arrow heads and a rotated label sitting on the line
c = [0.15 0.15 0.15];
ym = 0.5*(ya + yb);
CombustorPlot.arrow2d(x, ym, x, ya, hs, c, 0.8);
CombustorPlot.arrow2d(x, ym, x, yb, hs, c, 0.8);
if ~isempty(lab)
    text(x, ym, lab, 'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'BackgroundColor', 'w', 'Margin', 1, 'FontSize', 9);
end
end



function zone_bracket(xa, xb, y, lab)
plot([xa xb], [y y], 'k-');
plot([xa xa], [y - 0.15, y + 0.15], 'k-');
plot([xb xb], [y - 0.15, y + 0.15], 'k-');
text((xa + xb)/2, y + 0.3, lab, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end



function [X, Y] = hole_circles(xc, ys, rad)
% NaN-separated circles of radius rad at (xc, ys(k))
t = linspace(0, 2*pi, 33);
X = []; Y = [];
for k = 1:numel(ys)
    X = [X, xc + rad*cos(t), NaN];       %#ok<AGROW>
    Y = [Y, ys(k) + rad*sin(t), NaN];    %#ok<AGROW>
end
end

%% ======================================================================
%%  OUTPUT: figures
%% ======================================================================


function plot_results(R)
if isfield(R, 'main')
    CombustorPlot.plot_main(R.main);
    CombustorPlot.draw_main_views(R.main);
end
if isfield(R, 'ab')
    CombustorPlot.plot_ab(R.ab);
    CombustorPlot.draw_ab_geometry(R.ab);
end
CombustorGeometry3D.draw_3d_views(R);            % 3-D revolve of the chamber (angle chosen by the designer)
end



function plot_main(M)
r = M.res;
C = CombustorCore.consts();
%% Figure 1: air partition, liner cooling and liner height
fh = CombustorPlot.newfig('Main burner: air partition and liner design', 1100, 780);
CombustorPlot.subax(2, 2, 1);
bar([r.mu_pz r.mu_sz r.mu_c r.mu_dz]);
set(gca, 'XTickLabel', {'Primary', 'Secondary', 'Cooling', 'Dilution'});
ylabel('Air mass fraction'); grid on;
title('Air partition (Table 9.E4)');
CombustorPlot.subax(2, 2, 2);
TgR = 3000:100:4000;
TgK = TgR*C.degR;
mpz = zeros(size(TgK));
msz = mpz;
mcv = mpz;
mdz = mpz;
for i = 1:numel(TgK)
    phz = (TgK(i) - M.in.Tt31)/(r.eps_pz*r.dTmax);      % Eq. (9.92)
    phs = (TgK(i) - M.in.Tt31)/r.dTmax;                 % Eq. (9.97)
    mpz(i) = r.phi4/phz;
    msz(i) = r.phi4/phs - mpz(i);
    ec = (TgK(i) - r.Tm)/(TgK(i) - r.Tc);
    mcv(i) = CombustorCore.cool_fraction(ec, r.coolType);
    mdz(i) = 1 - mpz(i) - msz(i) - mcv(i);
end
plot(TgR, mcv, 'b-o', TgR, msz, 'k-^', TgR, mdz, 'g-s', 'LineWidth', 1.2); hold on;
plot(r.Tg/C.degR, r.mu_c, 'bp', 'MarkerSize', 12, 'MarkerFaceColor', 'b');
xlabel('Design gas temperature Tg [R]'); ylabel('Air mass fraction');
legend('cooling', 'secondary', 'dilution', 'design point', 'Location', 'best');
title('Air fractions vs Tg (cf. Fig. 9.E3)'); grid on;
CombustorPlot.subax(2, 2, 3);
mu = linspace(0.05, 0.6, 100);
al = 1 - mu.^(2/3)/r.dPq^(1/3);
plot(mu, al, 'k-', 'LineWidth', 1.5); hold on;
plot(r.muA, r.alpha, 'ro', 'MarkerFaceColor', 'r');
xlabel('mu_A = mu_{sz} + mu_{dz}'); ylabel('alpha_{opt} = H_L/H_r');
title('Optimum liner-to-reference height (Eq. 9.109)'); grid on;
CombustorPlot.subax(2, 2, 4);
eta = linspace(0.6, 1.0, 60);
plot(eta, r.Cpid*(1 - eta), 'b-', 'LineWidth', 1.5); hold on;
plot(r.etaD, r.Cpid*(1 - r.etaD), 'ro', 'MarkerFaceColor', 'r');
dPr = (M.in.Pt31 - M.in.Pt32)/(M.in.Pt31 - M.in.P31);
plot([0.6 1.0], [dPr dPr], 'k--');
xlabel('Diffuser efficiency \eta_D'); ylabel('(\DeltaP_t/q_1) diffuser');
legend('Eq. (9.66)', 'design', 'allocated', 'Location', 'best');
title('Diffuser loss vs efficiency'); grid on;

CombustorPlot.savepng(fh, 'main_fig1_air_partition_and_liner');

%% Figure 2: jets, swirlers, holes and stirring
fh = CombustorPlot.newfig('Main burner: jets, swirlers, holes and stirring', 1100, 780);
CombustorPlot.subax(2, 2, 1);
qj = r.dPq;
qAv = linspace(0.02, qj*0.99, 100);
YdJ = 1.15*sqrt(qj/M.holes_sec.qL)*sqrt(1 - qAv/qj);
plot(qAv, YdJ, 'k-', 'LineWidth', 1.5); hold on;
plot(M.holes_sec.qA, M.holes_sec.YdJ, 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
plot(M.holes_dil.qA, M.holes_dil.YdJ, 'g^', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
xlabel('Annulus ratio q_A/q_r'); ylabel('Y_{max}/d_j');
legend('Eq. (9.107)', 'secondary', 'dilution', 'Location', 'best');
title('Jet penetration (secondary and dilution)'); grid on;
CombustorPlot.subax(2, 2, 2);
ang = linspace(20, 65, 100);
Sg = (2/3)*tan(ang*C.deg).*(1 - (r.rh/r.rt)^3)./(1 - (r.rh/r.rt)^2);
plot(ang, Sg, 'k-', 'LineWidth', 1.5); hold on;
plot([20 65], [0.6 0.6], 'r--');
plot([20 65], [1.0 1.0], 'r--');
plot(r.asw, r.Sp, 'bo', 'MarkerFaceColor', 'b');
xlabel('Swirler angle \alpha_{sw} [deg]'); ylabel('Swirl number S');
title('Swirl number (Eq. 9.48), band 0.6-1.0'); grid on;
CombustorPlot.subax(2, 2, 3);
bar([M.holes_sec.dj M.holes_sec.dh M.holes_dil.dj M.holes_dil.dh]*1e3);
set(gca, 'XTickLabel', {'Sec d_j', 'Sec d_h', 'Dil d_j', 'Dil d_h'});
ylabel('Diameter [mm]'); grid on;
title('Jet diameters (vena contracta and hole)');
CombustorPlot.subax(2, 2, 4);
bar([r.dPq, r.dPq_min]);
set(gca, 'XTickLabel', {'allocated', 'stirring min.'});
ylabel('(\DeltaP_t/q_r)'); grid on;
title('Total pressure loss: allocated vs stirring minimum');

CombustorPlot.savepng(fh, 'main_fig2_jets_swirl_holes');

%% Figure 3: primary-zone WSR kinetics
if ~isempty(M.kin)
    fh = CombustorPlot.newfig('Main burner: primary-zone WSR kinetics (Eq. 9.19, Table 9.3)', 1100, 780);
    taus = logspace(-7, -3, 13);
    K = CombustorAfterburner.kin_mechanism();
    nF = CombustorAfterburner.kin_fresh_comp(K, r.phi_pz);
    nS = CombustorAfterburner.kin_hot_start(K, CombustorAfterburner.kin_burned_comp(K, r.phi_pz));
    S = CombustorAfterburner.kin_struct(K, nF, M.in.Tt32, M.in.Pt32, r.phi_pz, r.dTmax);
    [ev, Tv] = CombustorAfterburner.kin_sweep(S, nS, taus);
    CombustorPlot.subax(2, 2, 1);
    semilogx(taus, ev, 'b-o', 'LineWidth', 1.2); hold on;
    if ~isnan(M.kin.tBO)
        plot([M.kin.tBO M.kin.tBO], [0 1], 'r--');
    end
    plot([M.kin.tau M.kin.tau], [0 1], 'k:');
    xlabel('Residence time \tau [s]'); ylabel('Fuel conversion \epsilon');
    legend('WSR steady state', 't_{BO}', 'design \tau', 'Location', 'best');
    title('WSR stationary states (cf. Fig. 9.10)'); grid on;
    CombustorPlot.subax(2, 2, 2);
    semilogx(taus, Tv, 'r-o', 'LineWidth', 1.2); hold on;
    if ~isnan(M.kin.tBO)
        plot([M.kin.tBO M.kin.tBO], [min(Tv) max(Tv)], 'r--');
    end
    xlabel('Residence time \tau [s]'); ylabel('T [K]');
    title('Gas temperature (Eq. 9.23)'); grid on;
    CombustorPlot.subax(2, 2, 3);
    sel = {'O2', 'N2', 'H2O', 'CO2', 'CO', 'OH', 'H', 'O', 'NO', 'CH2O'};
    xv = zeros(numel(sel), 1);
    for i = 1:numel(sel)
        k = find(strcmp(K.sp, sel{i}), 1);
        if ~isempty(k)
            xv(i) = M.kin.x(k);
        end
    end
    bar(xv);
    set(gca, 'XTickLabel', sel, 'XTickLabelRotation', 45);
    ylabel('Mole fraction'); grid on;
    title('Design-point composition (WSR)');
    CombustorPlot.subax(2, 2, 4);
    axis off;
    txt = {sprintf('tau_design = %.3e s', M.kin.tau), ...
           sprintf('eps (WSR) = %.4f   (target %.2f)', M.kin.eps, r.eps_pz), ...
           sprintf('T (WSR) = %.0f K   (Tg design %.0f K)', M.kin.T, r.Tg), ...
           sprintf('t_BO = %.3e s   (book KINETX 4.4e-6 s)', M.kin.tBO), ...
           sprintf('tau / t_BO = %.2f', M.kin.tau/M.kin.tBO)};
    text(0.02, 0.9, txt, 'FontSize', 11, 'VerticalAlignment', 'top');
    title('Summary');
    CombustorPlot.savepng(fh, 'main_fig3_primary_zone_kinetics');
end
end



function plot_ab(A)
r = A.res;
C = CombustorCore.consts();
%% Figure 4: afterburner diffuser, shear layer and losses
fh = CombustorPlot.newfig('Afterburner: diffuser, mixing and losses', 1100, 780);
CombustorPlot.subax(2, 2, 1);
xs = [0, r.Lmixer + r.Lm, r.Lmixer + r.Lm + r.Ld]*1e3;
plot(xs, [r.ro1 r.ro1 r.ro1]*1e3, 'k-', 'LineWidth', 2); hold on;
plot(xs, [r.ri1 r.rim 0]*1e3, 'b-', 'LineWidth', 2);
xlabel('x from station 6A [mm]'); ylabel('radius [mm]');
legend('outer wall', 'inner wall (centre body)', 'Location', 'best');
title('Diffuser 6A -> 6.1 (Sec. 9.4.2.2)'); grid on;
CombustorPlot.subax(2, 2, 2);
ar = linspace(1.05, 2.6, 80);
etaa = (r.etaM*r.AR^2*(1 - 1./ar.^2) + 2*(r.AR./ar - 1))/(r.AR^2 - 1);
plot(ar, etaa, 'k-', 'LineWidth', 1.5); hold on;
plot(r.Am/r.A6A, r.etaC, 'ro', 'MarkerFaceColor', 'r');
xlabel('A_m / A_1'); ylabel('Combined diffusion efficiency \eta_D');
title('Diffusion efficiency (Eq. 9.128)'); grid on;
CombustorPlot.subax(2, 2, 3);
rr = linspace(0.5, 0.995, 80);
Gm = zeros(size(rr));
for i = 1:numel(rr)
    Gm(i) = CombustorAfterburner.ab_growth(rr(i), r.sd);
end
plot(rr, r.Cdelta*Gm, 'k-', 'LineWidth', 1.5); hold on;
plot(r.rv, r.Cdelta*CombustorAfterburner.ab_growth(r.rv, r.sd), 'ro', 'MarkerFaceColor', 'r');
xlabel('velocity ratio r = U_{16}/U_6'); ylabel('d(\delta)/dx');
title('Shear-layer growth (Eq. 9.56, as printed)'); grid on;
CombustorPlot.subax(2, 2, 4);
bar([r.CD*r.B, r.dPq_wet]);
set(gca, 'XTickLabel', {'dry (dPt/q1)', 'wet (dPt/q1)'});
ylabel('loss coefficient'); grid on;
title('Afterburner loss coefficient (Eq. 9.85)');

CombustorPlot.savepng(fh, 'ab_fig4_diffuser_mixing_losses');

%% Figure 5: flameholders and blowout
fh = CombustorPlot.newfig('Afterburner: flameholders and blowout (Table 9.3)', 1100, 780);
CombustorPlot.subax(2, 2, 1);
wh = linspace(0.25, 0.5, 60);
Bw = 1.034*wh - 0.1;
CDw = wh.^2./(Bw.*(1 - wh).^2);
plot(wh, Bw, 'k-', wh, CDw, 'b--', wh, CDw.*Bw, 'r-.', 'LineWidth', 1.3); hold on;
plot(r.WH, r.B, 'ko', r.WH, r.CD, 'bs', r.WH, r.dry, 'r^');
xlabel('W/H'); legend('B = D/H', 'C_D', 'dry loss', 'Location', 'best');
title('Vee-gutter parameters (Eqs. 9.84, 9.137)'); grid on;
CombustorPlot.subax(2, 2, 2);
Hw = (r.U61*r.tBO)./(4*wh.*(1 - wh));
plot(wh, Hw*1e3, 'k-', 'LineWidth', 1.5); hold on;
plot(r.WH, r.Hmin*1e3, 'ro', 'MarkerFaceColor', 'r');
xlabel('W/H'); ylabel('H_{min} [mm]');
title('Minimum channel height (Eq. 9.134)'); grid on;
CombustorPlot.subax(2, 2, 3);
semilogx(A.sweep.tau, A.sweep.eps, 'b-o', 'LineWidth', 1.2); hold on;
if ~isnan(r.tBO)
    plot([r.tBO r.tBO], [0 1], 'r--');
end
plot([r.ts r.ts], [0 1], 'k:');
xlabel('Residence time \tau [s]'); ylabel('Fuel conversion \epsilon');
legend('WSR steady state', 't_{BO}', 't_s (flameholder)', 'Location', 'best');
title('Afterburner WSR states (Table 9.3)'); grid on;
CombustorPlot.subax(2, 2, 4);
axis off;
txt = {sprintf('U1 = %.2f m/s, t_BO = %.3e s', r.U61, r.tBO), ...
       sprintf('H_{min} = %.3f mm, channel H = %.3f mm', r.Hmin*1e3, r.Hch*1e3), ...
       sprintf('t_s/t_BO = %.2f', r.ts/r.tBO), ...
       sprintf('flame spread length = %.2f mm', r.Lsp*1e3), ...
       sprintf('Station 7: M = %.4f, Pt7 wet = %.3f psi', r.M7, r.Pt7_wet/C.psi)};
text(0.02, 0.9, txt, 'FontSize', 11, 'VerticalAlignment', 'top');
title('Summary');
CombustorPlot.savepng(fh, 'ab_fig5_flameholders_blowout');
end




function draw_main_views(M)
% schematic 2-D figures of the main burner, all drawn from the design results
CombustorPlot.fig_air_partition(M);        % Fig. 9.23
CombustorPlot.fig_swirlers(M);             % Fig. 9.E5
CombustorPlot.fig_jets(M, 1);              % Fig. 9.33
CombustorPlot.fig_jets(M, 2);              % Fig. 9.34
CombustorPlot.fig_main_side(M);            % Fig. 9.E7
CombustorPlot.fig_hole_layout(M);          % Fig. 9.E6
end



function draw_ab_geometry(A)
CombustorPlot.fig_ab_diffuser(A);          % Fig. 9.27
CombustorPlot.fig_ab_endviews(A);          % Fig. 9.36
CombustorPlot.fig_ab_rings(A);             % Fig. 9.E12 (rings only)
CombustorPlot.fig_ab_full(A);              % complete afterburner side view
CombustorPlot.fig_ab_diffuser_grid(A);     % diffuser grid search
if ~isempty(A.nomix)
    CombustorPlot.fig_ab_nomix(A);         % alternate no-mix afterburner
end
end

%% ---------------------------------------------------------------------
%%  Fig. 9.23  air partitioning with the mass flow of every stream
%% ---------------------------------------------------------------------


function fig_air_partition(M)
C = CombustorCore.consts(); r = M.res; I = M.in;
m31 = I.mdot31; mf = I.mdotf; m4 = I.mdot4;
mPZ = r.mu_pz*m31; mSZ = r.mu_sz*m31; mDZ = r.mu_dz*m31; mC = r.mu_c*m31;
mA = mSZ + mDZ;
fh = CombustorPlot.newfig('Air partitioning (from design results)', 1300, 720);
hold on;
set(gca, 'Position', [0.02 0.03 0.96 0.90], 'FontSize', 9);
cB = [0.05 0.30 0.70]; cR = [0.80 0.10 0.10]; cG = [0.00 0.50 0.25]; cK = [0.10 0.10 0.10];
lw = @(mu) 1.2 + 9*mu;
ym = 27; yt = 40; yb = 14; yc1 = 44.5; yc2 = 9.5;
x0 = 40; Ltot = 62; xsp = 10; gp = 1.6;
Lz = [r.Lpz r.Lsz r.Ldz];
xz = x0 + Ltot*[0 cumsum(Lz)]/sum(Lz);          % zone boundaries (to scale with Lpz, Lsz, Ldz)
xs = xz(2); xd = xz(3); xe = xz(4);

% casing, dome and liner walls (gaps = secondary / dilution holes)
plot([0 xsp + 2 xe + 8], [ym + 7 49 49], '-', 'Color', cK, 'LineWidth', 2.2);
plot([0 xsp + 2 xe + 8], [ym - 7 5 5], '-', 'Color', cK, 'LineWidth', 2.2);
t = linspace(pi/2, 3*pi/2, 60);
plot(x0 + 9*cos(t), ym + 13*sin(t), '-', 'Color', cK, 'LineWidth', 2.2);
for yy = [yt yb]
    plot([x0 xs - gp], [yy yy], '-', 'Color', cK, 'LineWidth', 2.2);
    plot([xs + gp xd - gp], [yy yy], '-', 'Color', cK, 'LineWidth', 2.2);
    plot([xd + gp xe], [yy yy], '-', 'Color', cK, 'LineWidth', 2.2);
end
plot([xs xs], [yb yt], '--', 'Color', [0.55 0.55 0.55]);
plot([xd xd], [yb yt], '--', 'Color', [0.55 0.55 0.55]);

% inlet and the three branches (line width is proportional to the flow fraction)
CombustorPlot.arrow2d(-6, ym, xsp, ym, 3, cK, 6);
CombustorPlot.arrow2d(xsp, ym, x0 - 6, ym, 2.6, cR, lw(r.mu_pz));                 % primary air
plot([xsp 17], [ym yc1], '-', 'Color', cB, 'LineWidth', lw(r.muA));  % annulus air
plot([17 xs], [yc1 yc1], '-', 'Color', cB, 'LineWidth', lw(r.muA));
plot([xs xd], [yc1 yc1], '-', 'Color', cB, 'LineWidth', lw(r.mu_dz));
CombustorPlot.arrow2d(xs, yc1, xs, yt - 7, 2.4, cB, lw(r.mu_sz));                  % secondary jets
CombustorPlot.arrow2d(xd, yc1, xd, yt - 7, 2.4, cB, lw(r.mu_dz));                  % dilution jets
plot([xsp 16], [ym yc2], '-', 'Color', cG, 'LineWidth', lw(r.mu_c)); % liner cooling air
plot([16 xe], [yc2 yc2], '-', 'Color', cG, 'LineWidth', lw(r.mu_c));
for xx = linspace(x0 + 4, xe - 4, 9)
    CombustorPlot.arrow2d(xx, yc2 + 1.5, xx + 3, yb + 1.2, 1.3, cG, 1.0);
end
% products inside the liner and exit
CombustorPlot.arrow2d(x0 + 4, ym - 5, xs - 4, ym - 5, 2.4, cK, 1.5);
CombustorPlot.arrow2d(xs + 4, ym - 5, xd - 4, ym - 5, 2.4, cK, 2.5);
CombustorPlot.arrow2d(xd + 4, ym - 5, xe - 2, ym - 5, 2.4, cK, 3.5);
CombustorPlot.arrow2d(xe + 1, ym, xe + 22, ym, 3, cK, 6);

% zone names
nm = {'Primary zone', 'Secondary zone', 'Dilution zone'};
for i = 1:3
    text(0.5*(xz(i) + xz(i + 1)), yt - 2.5, {nm{i}, sprintf('L = %.1f mm', Lz(i)*1e3)}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8.5, 'FontWeight', 'bold');
end

% mass flow labels
text(-11, ym + 4, {sprintf('m_{3.1} = %.2f kg/s', m31), sprintf('(%.2f lbm/s)', m31/C.lbm)}, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
text(xsp + 2, ym + 1.3, sprintf('m_{PZ} = %.2f kg/s', mPZ), 'Color', cR, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
text(14, 51, {sprintf('m_A = %.2f kg/s', mA), sprintf('(%.2f lbm/s)', mA/C.lbm)}, 'Color', cB, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
text(xs, 51, {sprintf('m_{SZ} = %.2f kg/s', mSZ), sprintf('(%.2f lbm/s)', mSZ/C.lbm)}, 'Color', cB, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
text(xd, 51, {sprintf('m_{DZ} = %.2f kg/s', mDZ), sprintf('(%.2f lbm/s)', mDZ/C.lbm)}, 'Color', cB, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
text(0.5*(x0 + xe), 3.2, sprintf('m_C = %.2f kg/s  (%.2f lbm/s)  liner cooling air', mC, mC/C.lbm), 'Color', cG, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
text(xe + 2, ym - 3, {sprintf('m_4 = %.2f kg/s', m4), sprintf('(%.2f lbm/s)', m4/C.lbm), 'm_4 = m_{3.1} + m_f'}, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontWeight', 'bold');

% table of all flows
rows = {'m3.1', m31, 1; 'mPZ', mPZ, r.mu_pz; 'mSZ', mSZ, r.mu_sz; 'mDZ', mDZ, r.mu_dz; ...
        'mC', mC, r.mu_c; 'mA = mSZ+mDZ', mA, r.muA; 'mf (fuel)', mf, mf/m31; 'm4 = m3.1+mf', m4, m4/m31};
tb = cell(size(rows, 1) + 1, 1);
tb{1} = sprintf('%-14s %9s %9s %9s', 'stream', 'kg/s', 'lbm/s', '% of m3.1');
for i = 1:size(rows, 1)
    tb{i + 1} = sprintf('%-14s %9.3f %9.3f %9.2f', rows{i, 1}, rows{i, 2}, rows{i, 2}/C.lbm, 100*rows{i, 3});
end
text(-11, -4, tb, 'FontName', 'Courier', 'FontSize', 9, 'Interpreter', 'none', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
text(48, -4, {sprintf('Mass balance: m_{PZ} + m_A + m_C = %.3f kg/s  (m_{3.1} = %.3f kg/s)', mPZ + mA + mC, m31), ...
    sprintf('Airblast air inside m_{PZ}: m_{sw} = %.2f kg/s (3 lbm air per lbm fuel)', r.mdot_sw), ...
    sprintf('Line width of each arrow is proportional to its share of m_{3.1}')}, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
title(sprintf('Air partitioning: \\phi_{pz} = %.2f, T_g = %.0f K, \\mu_{pz} = %.3f, \\mu_{sz} = %.3f, \\mu_c = %.3f, \\mu_{dz} = %.3f', ...
    r.phi_pz, r.Tg, r.mu_pz, r.mu_sz, r.mu_c, r.mu_dz));
axis equal; xlim([-12 144]); ylim([-27 58]); axis off;
CombustorPlot.savepng(fh, 'fig_9_23_air_partition');
end

%% ---------------------------------------------------------------------
%%  Fig. 9.E5  primary swirlers and atomizers
%% ---------------------------------------------------------------------


function fig_swirlers(M)
r = M.res;
fh = CombustorPlot.newfig('Primary swirlers and atomizers (from design results)', 1100, 640);
hold on;
ro = r.ro32*1e3; ri = r.ri32*1e3; rm = r.rm32*1e3; HL = r.HL*1e3; rt = r.rt*1e3; rh = r.rh*1e3;
Pn = 2*pi*rm/r.Nnoz;                       % circumferential pitch of one nozzle
nsh = min(3, r.Nnoz);
xr = nsh*Pn;
plot([0 xr], [ro ro], 'k-', 'LineWidth', 2.4);
plot([0 xr], [ri ri], 'k-', 'LineWidth', 2.4);
plot([0 xr], [rm + HL/2, rm + HL/2], 'k-', 'LineWidth', 1.5);
plot([0 xr], [rm - HL/2, rm - HL/2], 'k-', 'LineWidth', 1.5);
tt = linspace(0, 2*pi, 121);
for k = 1:nsh
    cx = (k - 0.5)*Pn;
    fill(cx + rt*cos(tt), rm + rt*sin(tt), [0.90 0.93 0.97], 'EdgeColor', 'k', 'LineWidth', 1.4);
    for j = 1:r.Nvane                       % swirl vanes (actual vane count)
        a = 2*pi*(j - 1)/r.Nvane;
        plot(cx + [rh rt]*cos(a), rm + [rh rt]*sin(a), 'k-', 'LineWidth', 0.8);
    end
    fill(cx + rh*cos(tt), rm + rh*sin(tt), [1 1 1], 'EdgeColor', 'k', 'LineWidth', 1.4);
    text(cx, rm, {'airblast', 'atomizer'}, 'HorizontalAlignment', 'center', 'FontSize', 8);
end
text(-4, ro, 'outer casing', 'HorizontalAlignment', 'right');
text(-4, rm + HL/2, 'outer liner', 'HorizontalAlignment', 'right');
text(-4, rm - HL/2, 'inner liner', 'HorizontalAlignment', 'right');
text(-4, ri, 'inner casing', 'HorizontalAlignment', 'right');
CombustorPlot.dim_v(xr + 8, rm - HL/2, rm + HL/2, sprintf('H_L = %.2f mm', HL), 4);
CombustorPlot.dim_v(xr + 24, ri, ro, sprintf('H_r = %.2f mm', ro - ri), 4);
CombustorPlot.dim_h(0, Pn, ro + 8, sprintf('pitch = %.2f mm', Pn), 4);
text(0.5*xr, ri - 8, {sprintf('N_{noz} = %d swirlers around the CombustorCore.annulus (%d shown, unrolled)', r.Nnoz, nsh), ...
    sprintf('r_t = %.2f mm,  r_h = %.2f mm,  \\alpha_{sw} = %.0f deg,  S = %.3f,  A_{sw} = %.1f mm^2 per nozzle', ...
    rt, rh, r.asw, r.Sp, r.Asw*1e6)}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
axis equal; xlim([-48 xr + 36]); ylim([ri - 30, ro + 18]);
xlabel('circumferential distance [mm]'); ylabel('radius [mm]');
title('Layout of primary air swirlers and atomizers (to scale)');
box on;
CombustorPlot.savepng(fh, 'fig_9_E5_swirlers');
end

%% ---------------------------------------------------------------------
%%  Fig. 9.33 / 9.34  secondary and dilution zone jets
%% ---------------------------------------------------------------------


function fig_jets(M, kfig)
r = M.res; Hs = M.holes_sec; Hd = M.holes_dil; I = M.in;
HL = r.HL*1e3; Hr = r.H32*1e3;
Lpz = r.Lpz*1e3; Lsz = r.Lsz*1e3; Ldz = r.Ldz*1e3; Ltr = r.Ltr*1e3;
rm = r.rm32*1e3; yo4 = r.ro4*1e3 - rm; yi4 = r.ri4*1e3 - rm;
tg = r.Tg/I.Tt32;
UA1 = r.Ur*r.muA/(1 - r.alpha);                      % annulus velocity before the secondary holes
UA2 = r.Ur*r.mu_dz/(1 - r.alpha);                    % annulus velocity before the dilution holes
UPZ = r.Ur*tg*r.mu_pz/r.alpha;                       % liner velocity in the primary zone
USZ = r.Ur*tg*(r.mu_pz + r.mu_sz)/r.alpha;           % liner velocity after the secondary jets
xs = Lpz; xd = Lpz + Lsz; xL = xd + Ldz; x4 = xL + Ltr;
yl = HL/2; yc = Hr/2;
if kfig == 1
    nm = 'Secondary zone air jet trajectories and nomenclature';
    fn = 'fig_9_33_secondary_zone';
    xw = [-0.75*HL, xd + 0.25*HL];
else
    nm = 'Dilution zone air jets, liner and transition duct';
    fn = 'fig_9_34_dilution_zone';
    xw = [xs - 0.25*Lsz, x4 + 0.1*Ltr];
end
W = xw(2) - xw(1);
fh = CombustorPlot.newfig(nm, 1250, 600);
hold on;
cK = [0.10 0.10 0.10]; cB = [0.05 0.30 0.70]; cR = [0.80 0.10 0.10];
xa = xw(1);
% casings and liner
plot([xa 0 xL x4], [yc yc yc yo4], 'k-', 'LineWidth', 2.4);
plot([xa 0 xL x4], [-yc -yc -yc yi4], 'k-', 'LineWidth', 2.4);
plot([0 xL], [yl yl], 'k-', 'LineWidth', 1.8);
plot([0 xL], [-yl -yl], 'k-', 'LineWidth', 1.8);
plot([xL x4], [yl yo4], 'k-', 'LineWidth', 1.8);
plot([xL x4], [-yl yi4], 'k-', 'LineWidth', 1.8);
t = linspace(pi/2, 3*pi/2, 60);
plot(0.45*yl*cos(t), yl*sin(t), 'k-', 'LineWidth', 1.8);          % dome
plot([xs xs], [-yl yl], ':', 'Color', [0.5 0.5 0.5]);
plot([xd xd], [-yl yl], ':', 'Color', [0.5 0.5 0.5]);
plot([xL xL], [-yl yl], ':', 'Color', [0.5 0.5 0.5]);
% jets: centre line and a widening envelope, penetration = H_L/4 (secondary), H_L/3 (dilution)
jetspec = {xs, Lsz, HL/4, Hs.dj*1e3; xd, Ldz, HL/3, Hd.dj*1e3};
if kfig == 1
    qlist = 1;                       % dilution jets lie outside this window
else
    qlist = [1 2];
end
for q = qlist
    xj = jetspec{q, 1}; Lj = jetspec{q, 2}; ym = jetspec{q, 3}; dj = jetspec{q, 4};
    s = linspace(0, Lj, 80);
    ycl = ym*(1 - exp(-s/(0.9*ym)));
    for sg = [1 -1]
        plot(xj + s, sg*(yl - ycl), '--', 'Color', cB, 'LineWidth', 1.3);
        plot(xj + s, sg*(yl - ycl - 0.5*dj - 0.10*s), ':', 'Color', cB);
        plot(xj + s, sg*(yl - ycl + 0.5*dj + 0.10*s), ':', 'Color', cB);
        plot(xj, sg*yl, 's', 'MarkerFaceColor', cR, 'MarkerEdgeColor', cR, 'MarkerSize', 5);
    end
    xdm = xj + 0.80*Lj;
    CombustorPlot.dim_v(xdm, yl, yl - ym, '', 0.07*HL);
    if q == 1
        lab = 'Y_{max} = H_L/4';
    else
        lab = 'Y_{max} = H_L/3';
    end
    text(xdm + 0.01*W, yl - 0.5*ym, lab, 'FontSize', 9, 'BackgroundColor', 'w', 'Margin', 1);
end
% velocity arrows
yann = 0.5*(yl + yc);
if kfig == 1
    CombustorPlot.arrow2d(0.08*xs, yann, 0.9*xs, yann, 0.2*HL, cK, 2);
    CombustorPlot.arrow2d(0.12*xs, 0, 0.8*xs, 0, 0.2*HL, cK, 2);
    text(0.5*xs, yc + 0.03*Hr, sprintf('U_A \\approx %.1f m/s', UA1), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(0.45*xs, 0.06*Hr, sprintf('U_{PZ} \\approx %.1f m/s', UPZ), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    CombustorPlot.arrow2d(xs + 0.04*Lsz, 0, xs + 0.18*Lsz, 0, 0.2*HL, cK, 2);
    text(xs + 0.11*Lsz, -0.06*Hr, sprintf('U_{SZ} \\approx %.1f m/s', USZ), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    text(xs, yc + 0.20*Hr, {'secondary holes', sprintf('N = %d, d_h = %.2f mm', CombustorCore.sec_total(Hs), Hs.dh*1e3)}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', cR, 'FontWeight', 'bold');
    CombustorPlot.dim_h(0, xs, -yc - 0.10*Hr, sprintf('L_{PZ} = %.1f mm', Lpz), 0.2*HL);
    CombustorPlot.dim_h(xs, xd, -yc - 0.10*Hr, sprintf('L_{SZ} = %.1f mm', Lsz), 0.2*HL);
else
    CombustorPlot.arrow2d(xs + 0.08*Lsz, yann, xd - 0.05*Lsz, yann, 0.2*HL, cK, 2);
    CombustorPlot.arrow2d(xs + 0.08*Lsz, 0, xd - 0.05*Lsz, 0, 0.2*HL, cK, 2);
    text(0.5*(xs + xd), yc + 0.03*Hr, sprintf('U_A \\approx %.1f m/s', UA2), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(0.5*(xs + xd), 0.06*Hr, sprintf('U_{SZ} \\approx %.1f m/s', USZ), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    text(xs, yc + 0.20*Hr, {'secondary holes', sprintf('N = %d', CombustorCore.sec_total(Hs))}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', cR, 'FontWeight', 'bold');
    text(xd, yc + 0.20*Hr, {'dilution holes', sprintf('N = %d, d_h = %.2f mm', round(Hd.Ntot), Hd.dh*1e3)}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', cR, 'FontWeight', 'bold');
    CombustorPlot.dim_h(xs, xd, -yc - 0.10*Hr, sprintf('L_{SZ} = %.1f mm', Lsz), 0.2*HL);
    CombustorPlot.dim_h(xd, xL, -yc - 0.10*Hr, sprintf('L_{DZ} = %.1f mm', Ldz), 0.2*HL);
    CombustorPlot.dim_h(xL, x4, -yc - 0.10*Hr, sprintf('L_{tr} = %.1f mm', Ltr), 0.2*HL);
end
% heights, on the left edge of the window
CombustorPlot.dim_v(xa + 0.02*W, -yc, yc, sprintf('H_r = %.1f mm', Hr), 0.05*Hr);
CombustorPlot.dim_v(xa + 0.07*W, -yl, yl, sprintf('H_L = %.1f mm', HL), 0.05*Hr);
axis equal; xlim(xw); ylim([-yc - 0.26*Hr, yc + 0.42*Hr]);
xlabel('x from the dome [mm]'); ylabel('radial offset from the mean radius r_{m3.2} [mm]');
title(sprintf('%s   (N_{noz} = %d, \\alpha = H_L/H_r = %.3f)', nm, r.Nnoz, r.alpha));
box on;
CombustorPlot.savepng(fh, fn);
end

%% ---------------------------------------------------------------------
%%  Fig. 9.E7  main burner side view
%% ---------------------------------------------------------------------


function fig_main_side(M)
C = CombustorCore.consts();
r = M.res; G = M.geo; Hs = M.holes_sec; Hd = M.holes_dil;
cin = C.in;
g = @(v) v/25.4;                                  % mm -> inch (G is stored in mm)
fh = CombustorPlot.newfig('Main burner side view (from design results)', 1300, 560);
hold on;
k = [0.10 0.10 0.10];
xL = (r.dx + r.Lliner)/cin;
% flame tube shading
fill(g([G.liner_o(1,1) G.liner_o(2,1) G.liner_i(2,1) G.liner_i(1,1)]), ...
     g([G.liner_o(1,2) G.liner_o(2,2) G.liner_i(2,2) G.liner_i(1,2)]), [1.00 0.93 0.85], 'EdgeColor', 'none');
plot(g(G.outer(:,1)), g(G.outer(:,2)), '-', 'Color', k, 'LineWidth', 2.4);
plot(g(G.inner(:,1)), g(G.inner(:,2)), '-', 'Color', k, 'LineWidth', 2.4);
plot(g(G.liner_o(:,1)), g(G.liner_o(:,2)), '-', 'Color', k, 'LineWidth', 1.6);
plot(g(G.liner_i(:,1)), g(G.liner_i(:,2)), '-', 'Color', k, 'LineWidth', 1.6);
plot(g(G.trans_o(:,1)), g(G.trans_o(:,2)), '-', 'Color', k, 'LineWidth', 1.6);
plot(g(G.trans_i(:,1)), g(G.trans_i(:,2)), '-', 'Color', k, 'LineWidth', 1.6);
plot(g(G.dome(:,1)), g(G.dome(:,2)), '-', 'Color', k, 'LineWidth', 1.6);
plot(g(G.splitter(:,1)), g(G.splitter(:,2)), '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
x0 = r.dx/cin; yc = r.rm32/cin; rti = r.rt/cin; rhi = r.rh/cin; Lswi = r.Lsw/cin;
% swirler drawn to scale: axial length Lsw upstream of the dome, tip radius rt, hub radius rh
fill([x0 - Lswi, x0, x0, x0 - Lswi], [yc - rti, yc - rti, yc + rti, yc + rti], [0.85 0.88 0.95], ...
    'EdgeColor', k, 'LineWidth', 1.4);
fill([x0 - Lswi, x0, x0, x0 - Lswi], [yc - rhi, yc - rhi, yc + rhi, yc + rhi], [0.6 0.6 0.6], ...
    'EdgeColor', k, 'LineWidth', 1.0);
text(g(G.splitter(1,1)) + 0.3, g(G.splitter(1,2)) + 0.45, 'splitter', 'FontSize', 9);
xs = (r.dx + r.Lpz)/cin;
xd = (r.dx + r.Lpz + r.Lsz)/cin;
ys_o = r.rLo/cin; ys_i = r.rLi/cin;
plot(xs, ys_o, 'rv', 'MarkerFaceColor', 'r'); plot(xs, ys_i, 'r^', 'MarkerFaceColor', 'r');
plot(xd, ys_o, 'gv', 'MarkerFaceColor', [0 0.6 0]); plot(xd, ys_i, '^', 'Color', [0 0.6 0], 'MarkerFaceColor', [0 0.6 0]);
ymax = max(g(G.outer(:,2))); ymin = min(g(G.inner(:,2)));
% hole labels go below the casing, joined to the holes by thin leader lines
plot([xs xs], [ymin - 0.5, ys_i], ':', 'Color', [0.5 0.5 0.5]);
plot([xd xd], [ymin - 0.5, ys_i], ':', 'Color', [0.5 0.5 0.5]);
text(xs, ymin - 0.6, {'secondary holes', sprintf('N = %d', CombustorCore.sec_total(Hs)), sprintf('d_h = %.2f mm', Hs.dh*1e3)}, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', 'r', 'FontSize', 9);
text(xd, ymin - 0.6, {'dilution holes', sprintf('N = %d', round(Hd.Ntot)), sprintf('d_h = %.2f mm', Hd.dh*1e3)}, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', [0 0.5 0], 'FontSize', 9);
text(x0 - Lswi - 0.2, yc, {'airblast atomizer', '+ primary swirler'}, 'HorizontalAlignment', 'right', 'FontSize', 9);
% station tags
stx = g(G.station_pts(:,1)); stn = {'3.1', '3.2', '3.9', '4'};
for i = 1:numel(stx)
    plot([stx(i) stx(i)], [ymin - 0.25, ymin - 0.05], 'k-');
    text(stx(i), ymin - 3.6, ['stn ' stn{i}], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8);
end
ytop = ymax + 1.0;
CombustorPlot.zone_bracket(x0, xs, ytop, 'L_{PZ}');
CombustorPlot.zone_bracket(xs, xd, ytop, 'L_{SZ}');
CombustorPlot.zone_bracket(xd, xL, ytop, 'L_{DZ}');
axis equal; xlim([-1.2, g(G.x_end) + 1.2]); ylim([ymin - 6.2, ytop + 1.6]);
grid on; box on;
xlabel('x [in]  (x = 0 at station 3.1)'); ylabel('r [in]');
title(sprintf('Main burner side view:  N_{noz} = %d,  H_L = %.3f in,  L_{liner} = %.2f in', ...
    r.Nnoz, r.HL/cin, r.Lliner/cin));
CombustorPlot.savepng(fh, 'fig_9_E7_main_burner_side');
end

%% ---------------------------------------------------------------------
%%  hole layout for one nozzle pitch, outer and inner liner shown separately
%% ---------------------------------------------------------------------


function fig_hole_layout(M)
C = CombustorCore.consts();
r = M.res; Hs = M.holes_sec; Hd = M.holes_dil; cin = C.in;
fh = CombustorPlot.newfig('Secondary and dilution hole layout (from design results)', 1200, 880);

if isfield(Hs, 'nOut'), noW = [Hs.nOut Hs.nInn]; else, noW = max(1, round(Hs.Nper/2))*[1 1]; end   % secondary holes per nozzle: outer, inner
nd = max(1, round(Hd.Nper/2));               % dilution holes per nozzle, per wall
xs_rel = r.Lpz/cin; xd_rel = (r.Lpz + r.Lsz)/cin; xL_rel = r.Lliner/cin;
walls = {'Outer liner', r.rLo; 'Inner liner', r.rLi};
cR = [0.80 0.10 0.10]; cG = [0.00 0.50 0.20];

for w = 1:2
    CombustorPlot.subax(2, 1, w);
    hold on; box on;
    rw = walls{w, 2};
    no = noW(w);                                   % secondary holes per nozzle on THIS wall
    Pn = 2*pi*rw/cin/r.Nnoz;                       % THIS wall's own circumferential pitch, inch
    % holes evenly spaced and inset from both edges of the pitch, so rows never collide
    sO = ((1:no) - 0.5)*Pn/no;                      % secondary holes, this wall
    sD = ((1:nd) - 0.5)*Pn/nd;                      % dilution holes, this wall
    pitch_s = Pn/no;  pitch_d = Pn/nd;              % centre-to-centre spacing, inch
    [Xs, Ys] = CombustorPlot.hole_circles(xs_rel, sO, Hs.dh/cin/2);
    [Xd, Yd] = CombustorPlot.hole_circles(xd_rel, sD, Hd.dh/cin/2);
    hs = plot(Xs, Ys, '-', 'Color', cR, 'LineWidth', 1.3);
    hd = plot(Xd, Yd, '-', 'Color', cG, 'LineWidth', 1.3);
    plot([0 0], [0 Pn], 'k-', 'LineWidth', 2);
    plot([xs_rel xs_rel], [0 Pn], '--', 'Color', [0.5 0.5 0.5]);
    plot([xd_rel xd_rel], [0 Pn], '--', 'Color', [0.5 0.5 0.5]);
    plot([xL_rel xL_rel], [0 Pn], 'k-', 'LineWidth', 1.5);
    plot([0 xL_rel], [0 0], 'k-'); plot([0 xL_rel], [Pn Pn], 'k-');
    CombustorPlot.zone_bracket(0, xs_rel, Pn + 0.14*Pn, 'L_{PZ}');
    CombustorPlot.zone_bracket(xs_rel, xd_rel, Pn + 0.14*Pn, 'L_{SZ}');
    CombustorPlot.zone_bracket(xd_rel, xL_rel, Pn + 0.14*Pn, 'L_{DZ}');
    legend([hs hd], { ...
        sprintf('secondary: %d on this wall, %d per nozzle (outer %d + inner %d) - d_h = %.2f mm, spacing = %.2f mm', no, sum(noW), noW(1), noW(2), Hs.dh*1e3, pitch_s*25.4), ...
        sprintf('dilution: %d/wall, %d total - d_h = %.2f mm, spacing = %.2f mm', nd, 2*nd, Hd.dh*1e3, pitch_d*25.4)}, ...
        'Location', 'eastoutside', 'FontSize', 8.5);
    axis equal; xlim([-0.3, xL_rel + 0.3]); ylim([-0.12*Pn, Pn + 0.34*Pn]);
    xlabel('x from dome [in]'); ylabel('circumferential pitch [in]');
    title(sprintf('%s (unrolled), r = %.1f mm, nozzle pitch = %.2f mm', walls{w, 1}, rw*1e3, Pn*25.4));
end
annotation(fh, 'textbox', [0 0.965 1 0.03], 'String', ...
    sprintf('Holes per nozzle: secondary %d (outer %d + inner %d), dilution %d (outer + inner) - circles to scale, liner unrolled', sum(noW), noW(1), noW(2), 2*nd), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10);
CombustorPlot.savepng(fh, 'fig_hole_layout');
end

%% ---------------------------------------------------------------------
%%  Fig. 9.27  afterburner combined diffuser with the mass flows
%% ---------------------------------------------------------------------


function fig_ab_diffuser(A)
C = CombustorCore.consts(); r = A.res; G = A.geo; I = A.in;
fh = CombustorPlot.newfig('Combined diffuser 6A -> 6.1 (from design results)', 1400, 640);
hold on;
set(gca, 'Position', [0.02 0.03 0.96 0.90], 'FontSize', 9);
cK = [0.10 0.10 0.10]; cB = [0.05 0.30 0.70]; cR = [0.80 0.10 0.10];
ro = r.ro1*1e3; ri1 = r.ri1*1e3; rim = r.rim*1e3; ri6 = I.ri6*1e3; rsp = r.rsplit*1e3; ri2 = r.ri2*1e3;
Lmx = r.Lmixer*1e3; xm = (r.Lmixer + r.Lm)*1e3; x6 = r.x6*1e3; xu = -r.Lduct*1e3; xend = r.xend*1e3;
% hub (centre body), outer wall, splitter and axis
fill([xu xu 0 Lmx xm xm], [0 ri6 ri1 ri1 rim 0], [0.82 0.82 0.82], 'EdgeColor', cK, 'LineWidth', 2);
plot([xu xend], [ro ro], '-', 'Color', cK, 'LineWidth', 2.4);
plot([xu 0], [rsp rsp], ':', 'Color', cK, 'LineWidth', 1.5);
plot([xu x6], [0 0], '-.', 'Color', [0.5 0.5 0.5]);
plot(G.gutters(:,1), G.gutters(:,2), '-', 'Color', cR, 'LineWidth', 2);
% station lines
xst = [0, xm, x6];
for i = 1:3
    plot([xst(i) xst(i)], [-135, ro + 55], ':', 'Color', [0.45 0.45 0.45]);
end
% area / height labels at the stations
lab = {{'Station 6A  (1)', sprintf('A_1 = %.4f m^2  (%.3f ft^2)', I.A6A, I.A6A/C.ft2), sprintf('H_1 = %.1f mm', ro - ri1)}, ...
       {'Section m', sprintf('A_m = %.4f m^2  (%.3f ft^2)', r.Am, r.Am/C.ft2), sprintf('H_m = %.1f mm', r.Hm*1e3)}, ...
       {'Station 6.1  (2)', sprintf('A_2 = %.4f m^2  (%.3f ft^2)', I.A61, I.A61/C.ft2), sprintf('H_2 = %.1f mm', r.H2*1e3)}};
for i = 1:3
    text(xst(i), ro + 62, lab{i}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
end
CombustorPlot.dim_v(35, ri1, ro, '', 20);
CombustorPlot.dim_v(xm + 25, rim, ro, '', 20);
CombustorPlot.dim_v(x6 - 25, ri2, ro, '', 20);
% length dimensions below the axis
CombustorPlot.dim_h(Lmx, xm, -60, sprintf('L_m = %.1f mm  (%.2f in)', r.Lm*1e3, r.Lm/C.in), 22);
CombustorPlot.dim_h(xm, x6, -60, sprintf('L_d = %.1f mm', r.Ld*1e3), 22);
if Lmx > 0
    CombustorPlot.dim_h(0, Lmx, -60, sprintf('mixer %.0f mm', Lmx), 22);
end
CombustorPlot.dim_h(Lmx, x6, -115, sprintf('L = L_m + L_d = %.1f mm', (r.Lm + r.Ld)*1e3), 22);
% mass flows
ycore = 0.5*(ri6 + rsp); ybyp = 0.5*(rsp + ro);
CombustorPlot.arrow2d(xu + 20, ycore, xu + 230, ycore, 24, cB, 2.5);
CombustorPlot.arrow2d(xu + 20, ybyp, xu + 230, ybyp, 24, cB, 1.5);
text(xu - 20, ycore, sprintf('m_6 (core) = %.2f kg/s  (%.2f lbm/s)', I.mdot6, I.mdot6/C.lbm), ...
    'HorizontalAlignment', 'right', 'Color', cB, 'FontWeight', 'bold');
text(xu - 20, ybyp, sprintf('m_{16} (bypass) = %.2f kg/s  (%.2f lbm/s)', I.mdot16, I.mdot16/C.lbm), ...
    'HorizontalAlignment', 'right', 'Color', cB, 'FontWeight', 'bold');
CombustorPlot.arrow2d(350, 320, 850, 320, 30, cK, 4);
text(600, 305, {sprintf('m_{6A} = m_6 + m_{16} = %.2f kg/s', I.mdot6A), sprintf('(%.2f lbm/s)', I.mdot6A/C.lbm)}, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
CombustorPlot.arrow2d(x6 + 80, 266, xend - 40, 266, 30, cR, 4);
text(x6 + 100, 276, {sprintf('m_7 = m_{6A} + m_{f,AB} = %.2f kg/s', I.mdot7), sprintf('(%.2f lbm/s)', I.mdot7/C.lbm), ...
    sprintf('m_{f,AB} = %.3f kg/s  (%.3f lbm/s)', I.mfAB, I.mfAB/C.lbm)}, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'Color', cR);
% flow table
tb = cell(6, 1);
tb{1} = sprintf('%-16s %9s %9s', 'stream', 'kg/s', 'lbm/s');
nmv = {'m6 (core)', 'm16 (bypass)', 'm6A = m6+m16', 'mf,AB (fuel)', 'm7 = m6A+mf,AB'};
val = [I.mdot6, I.mdot16, I.mdot6A, I.mfAB, I.mdot7];
for i = 1:5
    tb{i + 1} = sprintf('%-16s %9.3f %9.3f', nmv{i}, val(i), val(i)/C.lbm);
end
text(-800, -40, tb, 'FontName', 'Courier', 'FontSize', 9, 'Interpreter', 'none', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
title(sprintf('Afterburner combined diffuser (flat-wall + dump):  AR = %.3f,  \\eta_{Dm} = %.2f,  \\eta_D = %.3f,  half-angle 4.5 deg (9 deg included)', ...
    r.AR, r.etaM, r.etaC));
axis equal; xlim([-800 x6 + 650]); ylim([-270, ro + 200]); axis off;
CombustorPlot.savepng(fh, 'fig_9_27_ab_diffuser');
end

%% ---------------------------------------------------------------------
%%  Fig. 9.36  diffuser cross-sections (end view)
%% ---------------------------------------------------------------------


function fig_ab_endviews(A)
r = A.res; I = A.in; C = CombustorCore.consts();
fh = CombustorPlot.newfig('Afterburner diffuser cross-sections (from design results)', 1300, 520);
hold on;
set(gca, 'FontSize', 9);
ro = r.ro1*1e3; rin = [r.ri1, r.rim, r.ri2]*1e3;
nm = {'Station 6A  (1)', 'Section m', 'Station 6.1  (2)'};
ar = [I.A6A, r.Am, I.A61];
Hh = [r.ro1 - r.ri1, r.Hm, r.H2]*1e3;
t = linspace(0, 2*pi, 181);
sp_x = 2.6*ro;
for k = 1:3
    cx = (k - 1)*sp_x;
    xo = cx + ro*cos(t); yo = ro*sin(t);
    xi = cx + rin(k)*cos(t(end:-1:1)); yi = rin(k)*sin(t(end:-1:1));
    fill([xo xi], [yo yi], [0.70 0.80 0.95], 'EdgeColor', 'none');
    plot(xo, yo, 'k-', 'LineWidth', 2);
    if rin(k) > 1
        plot(cx + rin(k)*cos(t), rin(k)*sin(t), 'k-', 'LineWidth', 2);
    end
    plot(cx, 0, 'k+');
    text(cx, -ro - 0.06*ro, {nm{k}, sprintf('A = %.4f m^2  (%.3f ft^2)', ar(k), ar(k)/C.ft2), ...
        sprintf('r_o = %.1f mm,  r_i = %.1f mm', ro, rin(k)), sprintf('H = %.1f mm', Hh(k))}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
end
for k = 1:2
    xa = (k - 1)*sp_x + ro + 0.12*ro; xb = k*sp_x - ro - 0.12*ro;
    CombustorPlot.arrow2d(xa, 0, xb, 0, 0.1*ro, [0.1 0.1 0.1], 2);
    if k == 1
        l2 = sprintf('L_m = %.1f mm', r.Lm*1e3);
    else
        l2 = sprintf('L_d = %.1f mm', r.Ld*1e3);
    end
    text(0.5*(xa + xb), 0.05*ro, l2, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
text(0.5*(ro + 0.12*ro + sp_x - ro - 0.12*ro), -0.05*ro, sprintf('m_{6A} = %.2f kg/s', I.mdot6A), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Color', [0.05 0.3 0.7], 'FontWeight', 'bold');
title('Diffuser cross-sections 6A -> m -> 6.1, looking downstream (to scale)');
axis equal; axis off; xlim([-1.2*ro, 2*sp_x + 1.2*ro]); ylim([-2.1*ro, 1.2*ro]);
CombustorPlot.savepng(fh, 'fig_9_36_ab_diffuser_sections');
end

%% ---------------------------------------------------------------------
%%  Fig. 9.E12  vee-gutter rings (end view at station 6.1)
%% ---------------------------------------------------------------------


function fig_ab_rings(A)
r = A.res;
fh = CombustorPlot.newfig('Vee-gutter rings, end view at station 6.1', 800, 800);
hold on;
ro = r.ro1*1e3; ri2 = r.ri2*1e3; Dg = r.Dg*1e3; Hch = r.Hch*1e3;
rk = ri2 + ((1:r.Nr) - 0.5)*Hch;
t = linspace(0, 2*pi, 241);
fill(ro*cos(t), ro*sin(t), [0.96 0.96 0.96], 'EdgeColor', 'k', 'LineWidth', 2);
if ri2 > 1
    fill(ri2*cos(t), ri2*sin(t), [0.82 0.82 0.82], 'EdgeColor', 'k', 'LineWidth', 2);
end
for k = 0:r.Nr                                   % channel boundaries
    rb = ri2 + k*Hch;
    if rb > 1 && k < r.Nr
        plot(rb*cos(t), rb*sin(t), '--', 'Color', [0.55 0.55 0.55]);
    end
end
for k = 1:r.Nr
    ra = rk(k) + 0.5*Dg; rb = rk(k) - 0.5*Dg;
    fill([ra*cos(t), rb*cos(t(end:-1:1))], [ra*sin(t), rb*sin(t(end:-1:1))], [0.80 0.10 0.10], 'EdgeColor', 'none');
    text(rk(k)*cosd(35), rk(k)*sind(35), sprintf('ring %d', k), 'FontSize', 8, 'Color', 'w', ...
        'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end
text(0, -ro*1.06, {sprintf('%d vee-gutter rings,  W/H = %.2f,  B = D/H = %.3f', r.Nr, r.WH, r.B), ...
    sprintf('gutter width D = %.2f mm,  channel height H = %.2f mm', Dg, Hch), ...
    sprintf('ring radii r = %s mm', strtrim(sprintf('%.1f  ', rk))), ...
    'radial spokes are not sized by this code'}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
title('Vee-gutter ring layout, looking downstream (to scale)');
axis equal; axis off; xlim([-1.1*ro, 1.1*ro]); ylim([-1.45*ro, 1.1*ro]);
CombustorPlot.savepng(fh, 'fig_9_E12_vee_gutter_rings');
end

%% ---------------------------------------------------------------------
%%  complete afterburner side view
%% ---------------------------------------------------------------------


function fig_ab_full(A)
r = A.res; G = A.geo;
fh = CombustorPlot.newfig('Afterburner geometry (side view, from design results)', 1400, 560);
hold on;
cK = [0.10 0.10 0.10];
hub = [G.core_inner(1,1), 0; G.core_inner(1,:); G.inner(1:3,:); G.inner(4,:)];
fill(hub(:,1), hub(:,2), [0.82 0.82 0.82], 'EdgeColor', cK, 'LineWidth', 2);
plot(G.outer(:,1), G.outer(:,2), '-', 'Color', cK, 'LineWidth', 2.4);
plot(G.inner(4:5,1), G.inner(4:5,2), '-.', 'Color', [0.5 0.5 0.5]);
plot(G.bypass_split(:,1), G.bypass_split(:,2), ':', 'Color', cK, 'LineWidth', 1.5);
h1 = plot(G.gutters(:,1), G.gutters(:,2), '-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2);
h2 = plot(G.flame(:,1), G.flame(:,2), '--', 'Color', [0.9 0.5 0.1]);
h3 = plot(G.spray(:,1), G.spray(:,2), 'o', 'Color', [0.7 0 0.7], 'MarkerFaceColor', [0.7 0 0.7], 'MarkerSize', 5);
xs = [0, (r.Lmixer + r.Lm)*1e3, r.x6*1e3];
nm = {'6A', 'm', '6.1'};
for i = 1:3
    plot([xs(i) xs(i)], [0, r.ro1*1e3], ':', 'Color', [0.45 0.45 0.45]);
    text(xs(i), r.ro1*1e3 + 15, ['stn ' nm{i}], 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
end
legend([h1 h2 h3], {'vee-gutters', 'flame spread', 'fuel spray bars'}, 'Location', 'southoutside', 'Orientation', 'horizontal');
axis equal; grid on; box on;
ylim([0, r.ro1*1e3 + 110]);
xlabel('x [mm]  (x = 0 at station 6A)'); ylabel('r [mm]');
title(sprintf('Afterburner: %d vee-gutter rings, flame zone %.1f mm, total length %.0f mm', r.Nr, r.Lsp*1e3, r.Ltotal*1e3));
CombustorPlot.savepng(fh, 'ab_full_side_view');
end




function GD = diffuser_grid_search(etaM, ARd, thHalf)
% Flat-wall diffuser (included angle 2*theta = 9 deg), length ratio 4 < rmm*Lm/(rm1*H1) < 20,
% area ratio 1.5 < AR < 4.  Combined efficiency from Eq. (9.102) with Am/A1 = 1 + 2 tan(theta) Lr
% (Eq. 9.127 inverted).  Section m cannot be larger than the exit, so Am/A1 <= AR.
tn = tan(thHalf*pi/180);
ARv = 1.5:0.05:4;
Lrv = 4:0.02:20;
[ARg, Lg] = meshgrid(ARv, Lrv);
Xg = 1 + 2*tn*Lg;
eta = (etaM*ARg.^2.*(1 - 1./Xg.^2) + 2*(ARg./Xg - 1))./(ARg.^2 - 1);
eta(Xg > ARg) = NaN;
[eg, ig] = max(eta(:));
GD.ARv = ARv; GD.Lrv = Lrv; GD.eta = eta;
GD.eta_g = eg; GD.AR_g = ARg(ig); GD.Lr_g = Lg(ig); GD.x_g = Xg(ig);
GD.valid = (ARd >= 1.5 && ARd <= 4);
Xd = 1 + 2*tn*Lrv;
etad = (etaM*ARd^2*(1 - 1./Xd.^2) + 2*(ARd./Xd - 1))/(ARd^2 - 1);
etad(Xd > ARd) = NaN;
GD.Lr_curve = Lrv; GD.eta_curve = etad;
[eb, ib] = max(etad);
if isnan(eb)
    GD.valid = false;
    eb = NaN; ib = 1;
end
GD.eta_best = eb; GD.Lr_best = Lrv(ib); GD.x_best = Xd(ib);
GD.x_an = etaM*ARd;                                     % Eq. (9.103)
GD.Lr_an = (GD.x_an - 1)/(2*tn);
GD.eta_an = (1 - 2*etaM + (etaM*ARd)^2)/(etaM*(ARd^2 - 1));   % Eq. (9.104)
GD.ARd = ARd; GD.etaM = etaM; GD.theta = thHalf;
end



function fig_ab_diffuser_grid(A)
GD = A.grid; r = A.res;
fh = CombustorPlot.newfig('Afterburner diffuser grid search (2theta = 9 deg)', 1100, 520);
CombustorPlot.subax(1, 2, 1);
contourf(GD.ARv, GD.Lrv, GD.eta, 20); colorbar; hold on;
plot(GD.AR_g, GD.Lr_g, 'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
if GD.valid
    plot(GD.ARd, GD.Lr_best, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 8);
end
xlabel('area ratio AR'); ylabel('length ratio L/H_1');
title('\eta_D (Eq. 9.102): red = global best, circle = design AR');
CombustorPlot.subax(1, 2, 2);
plot(GD.Lr_curve, GD.eta_curve, 'k-', 'LineWidth', 1.5); hold on;
if GD.valid
    plot(GD.Lr_best, GD.eta_best, 'ro', 'MarkerFaceColor', 'r');
    plot(GD.Lr_an, GD.eta_an, 'bx', 'MarkerSize', 10, 'LineWidth', 1.5);
end
plot(r.Lm*r.rmm/(r.rm1*r.Hm*0 + r.rm1*(r.ro1 - r.ri1)), r.etaC, 'g+', 'MarkerSize', 10, 'LineWidth', 1.5);
grid on;
xlabel('length ratio L/H_1'); ylabel('\eta_D');
title(sprintf('design AR = %.3f: grid best (o), Eq. 9.103 (x), used (+)', GD.ARd));
CombustorPlot.savepng(fh, 'ab_fig_diffuser_grid');
end

%% ======================================================================
%%  ALTERNATE "NO-MIX" AFTERBURNER  (Sec. 9.4.2.6)
%% ======================================================================


function fig_ab_nomix(A)
r = A.res; G = A.geo; N = A.nomix;
fh = CombustorPlot.newfig('Alternate no-mix afterburner (Sec. 9.4.2.6) - side view', 1300, 560);
hold on;
cK = [0.10 0.10 0.10];
plot(G.outer(:,1), G.outer(:,2), '-', 'Color', cK, 'LineWidth', 2.4);
plot(G.inner(:,1), G.inner(:,2), '-', 'Color', cK, 'LineWidth', 2);
plot(G.nm_slip(:,1), G.nm_slip(:,2), '--', 'Color', [0.1 0.4 0.8], 'LineWidth', 1.8);
plot(G.nm_gutters(:,1), G.nm_gutters(:,2), '-', 'Color', [0.8 0.1 0.1], 'LineWidth', 2);
xm = (r.Lmixer + r.Lm)*1e3;
plot([xm xm], [0, r.ro1*1e3], ':', 'Color', [0.45 0.45 0.45]);
text(xm, r.ro1*1e3 + 12, 'flameholders at station m', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text(xm - 20, N.rslip*1e3, sprintf('slip surface r = %.1f mm', N.rslip*1e3), 'HorizontalAlignment', 'right', 'Color', [0.1 0.4 0.8]);
text(xm + 20, r.rim*1e3 + 0.5*N.Hs(1)*1e3, sprintf('core: H = %.1f mm, D = %.2f mm, %d ring(s)', N.Hs(1)*1e3, N.D(1)*1e3, N.Nv(1)), 'Color', [0.8 0.1 0.1]);
text(xm + 20, N.rslip*1e3 + 0.5*N.Hs(2)*1e3, sprintf('fan: H = %.1f mm, D = %.2f mm, %d ring(s)', N.Hs(2)*1e3, N.D(2)*1e3, N.Nv(2)), 'Color', [0.8 0.1 0.1]);
axis equal; grid on; box on;
ylim([0, r.ro1*1e3 + 60]);
xlabel('x [mm]  (x = 0 at station 6A)'); ylabel('r [mm]');
title(sprintf('No-mix afterburner: alpha = %.3f, fuel %.3f kg/s (%+.1f %% vs mixed)', N.alpha, N.mf_tot, 100*N.mf_incr));
CombustorPlot.savepng(fh, 'ab_fig_nomix');
end

%% ======================================================================
%%  3-D REVOLVE VIEW  (2-D meridional geometry revolved about the x axis)
%% ======================================================================

    end
end
