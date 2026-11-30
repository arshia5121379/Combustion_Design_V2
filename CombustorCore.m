classdef CombustorCore
    methods (Static)

function v = ask(prompt, def, key)
% numeric input with default (press ENTER to accept the default); answers are
% stored so the main-burner procedure can be re-run without asking again
if nargin < 3 || isempty(key), key = matlab.lang.makeValidName(prompt); end
if CombustorCore.ask_cache('has', key)
    v = CombustorCore.ask_cache('get', key);
    return
end
v = CombustorCore.ask_live(prompt, def);
CombustorCore.ask_cache('set', key, v);
end



function v = ask_live(prompt, def)
% numeric input with default (press ENTER to accept the default), never stored
s = input(sprintf('  %s [default %g]: ', prompt, def));
if isempty(s)
    v = def;
else
    v = s;
end
if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v)
    error('Input for "%s" must be a finite numeric value.', prompt);
end
end



function C = consts()
% unit conversions (book uses US units; the code works in SI) and gas data
C.lbm = 0.45359237;  C.in = 0.0254;   C.ft = 0.3048;  C.ft2 = 0.09290304;
C.psi = 6894.757;    C.degR = 5/9;    C.btu = 2326.0; C.lbf = 4.4482216;
C.Ru = 8314.46;      C.Ra = 287.0;    C.Mair = 28.97; C.Mprod = 28.8;
C.Rp = C.Ru/C.Mprod;                  % products gas constant, J/kg/K
C.MF = 167.0;                         % C12H23 molecular weight (Table 9.2), kg/kmol
C.x = 12;  C.y = 23;                  % jet-fuel surrogate C12H23
C.fst = (36*C.x + 3*C.y)/(103*(4*C.x + C.y));   % Eq. (9.2), = 0.0685
C.hPR = 18400*C.btu;                  % fuel heating value, J/kg (Table 9.2)
C.deg = pi/180;
end



function L = rl(L, fmt, varargin)
% append one line to a report cell array
L{end+1} = sprintf(fmt, varargin{:});
end



function [H, ro, ri] = annulus(A, rm)
% annulus from area and mean radius, A = 2*pi*rm*H, Eq. (9.122)
H = A/(2*pi*rm);
ro = rm + H/2;
ri = rm - H/2;
end



function mu = cool_fraction(e, ctype)
% liner cooling air fraction, Eqs. (9.95)/(9.96), in the form that reproduces
% the book's values (0.644 film, 0.155 effusion at eps = 0.794):
%   film:              mu = (1/6)  * eps/(1-eps) = (1/6)  (Tg-Tm)/(Tm-Tc)
%   transpiration/eff: mu = (1/25) * eps/(1-eps) = (1/25) (Tg-Tm)/(Tm-Tc)
if e <= 0
    mu = 0;
    return
end
if ctype == 1
    mu = e/(6*(1 - e));
else
    mu = e/(25*(1 - e));
end
end



function J = jet_holes(qj, qA, qL, HL, k, mdot_s, rho, Vj, CD, Nnoz)
% secondary (k = 4) or dilution (k = 3) air jets, Eqs. (9.107)-(9.119)
s2 = 1 - qA/qj;
if s2 <= 0
    error('Annulus dynamic pressure exceeds the jet dynamic pressure.');
end
sinth = sqrt(s2);                              % Eq. (9.115)
YdJ = 1.15*sqrt(qj/qL)*sinth;                  % Eq. (9.107) with sin(theta), Eq. (9.44)
dj = (HL/k)/YdJ;                               % Eq. (9.112)/(9.117): target penetration HL/k
Aj = pi*dj^2/4;                                % vena-contracta area
Ntot = mdot_s/(rho*Vj*Aj);                     % Eq. (9.113)/(9.118)
dh = dj/(sqrt(CD)*sinth);                      % Eq. (9.114): CD(theta) = CD90 sin^2(theta)
J.qA = qA; J.qL = qL; J.sinth = sinth; J.theta = asin(sinth);
J.YdJ = YdJ; J.dj = dj; J.dh = dh; J.Ntot = Ntot; J.Nper = Ntot/Nnoz;
end



function Hs = select_secondary_holes(Hs, Nnoz, rLo, rLi)
% Designer choice of the number of secondary holes on the OUTER and INNER liner.
% Counts are given PER NOZZLE (swirler sector), so the pattern repeats exactly
% around the annulus.  Checks (an error is reported but the program continues
% and asks again for rational values):
%   1) outer + inner must equal the calculated holes per nozzle (rounded to an
%      integer), i.e. total design holes = Nnoz*(outer+inner) = calculated total
%   2) centre-to-centre distance on each wall must not be smaller than
%      kSpace*d_h, otherwise neighbouring holes collide.
kSpace = CombustorCore.hole_kspace();   % minimum spacing in hole diameters (edit hole_kspace: 1.0 = holes touch, 0.5 = radius rule)
Nreq = round(Hs.Nper);
if Nreq < 2
    warning('Calculated secondary holes per nozzle (%.2f) is below 2; using 2 (1 outer + 1 inner).', Hs.Nper);
    Nreq = 2;
end
dh = Hs.dh;  need = kSpace*dh;
fprintf('    ---- secondary hole count (outer / inner liner) ----\n');
fprintf('    calculated total holes        = %.2f\n', Hs.Ntot);
fprintf('    calculated holes per nozzle   = %.2f  -> %d used (integer)\n', Hs.Nper, Nreq);
fprintf('    design total holes            = %d nozzles x %d = %d\n', Nnoz, Nreq, Nnoz*Nreq);
fprintf('    hole diameter d_h = %.3f mm, minimum centre-to-centre = %.3f mm\n', dh*1e3, need*1e3);
fprintf('    spacing at starting split (ceil(N/2) outer): outer %.2f mm, inner %.2f mm\n', ...
    CombustorCore.hole_spacing(ceil(Nreq/2), Nnoz, rLo)*1e3, CombustorCore.hole_spacing(Nreq - ceil(Nreq/2), Nnoz, rLi)*1e3);

mode = 1;
try
    mode = CombustorCore.ask_live('Hole split: 1 = designer chooses outer/inner, 2 = automatic', 1);
catch ME
    fprintf('    ERROR: %s  -> manual selection used.\n', ME.message);
end

no = NaN; ni = NaN; splitMode = 'designer';
if mode == 2
    [no, ni, ok] = CombustorCore.auto_hole_split(Nreq, Nnoz, rLo, rLi, need, dh);
    splitMode = 'automatic';
    if ~ok
        fprintf('    Automatic search failed; please select the counts manually.\n');
        mode = 1;
    end
end
if mode ~= 2
    splitMode = 'designer';
    no0 = max(1, min(Nreq - 1, ceil(Nreq/2)));          % suggested start
    while true
        try
            no = CombustorCore.ask_live('Number of secondary holes on the OUTER liner (per nozzle)', no0);
            ni = CombustorCore.ask_live('Number of secondary holes on the INNER liner (per nozzle)', Nreq - no);
            CombustorCore.check_hole_split(no, ni, Nreq, Nnoz, rLo, rLi, need, dh);
            break
        catch ME
            fprintf('    ERROR: %s\n', ME.message);
            fprintf('    Please enter rational values and try again.\n');
        end
    end
end

fprintf('    SELECTED: outer = %d, inner = %d per nozzle  (total %d = outer %d + inner %d)\n', ...
    no, ni, Nnoz*(no + ni), Nnoz*no, Nnoz*ni);
Hs.nOut = no;  Hs.nInn = ni;  Hs.NperDesign = no + ni;
Hs.NtotOut = Nnoz*no;  Hs.NtotInn = Nnoz*ni;  Hs.NtotDesign = Nnoz*(no + ni);
Hs.spacingOut = CombustorCore.hole_spacing(no, Nnoz, rLo);
Hs.spacingInn = CombustorCore.hole_spacing(ni, Nnoz, rLi);
Hs.minSpacing = need;
Hs.splitMode = splitMode;
end



function check_hole_split(no, ni, Nreq, Nnoz, rLo, rLi, need, dh)
% throws an error (caught by the caller) if the chosen split is not acceptable
if any([no ni] < 1) || any([no ni] ~= round([no ni]))
    error('Hole counts must be positive integers (got outer = %g, inner = %g).', no, ni);
end
if no + ni ~= Nreq
    error(['Outer + inner = %d per nozzle (total %d), but the calculated value is %d per nozzle ' ...
           '(total %d). The two must be equal.'], no + ni, Nnoz*(no + ni), Nreq, Nnoz*Nreq);
end
so = CombustorCore.hole_spacing(no, Nnoz, rLo);  si = CombustorCore.hole_spacing(ni, Nnoz, rLi);
msg = '';
if so < need
    msg = sprintf(['%sOuter liner: centre-to-centre distance %.2f mm < minimum %.2f mm (d_h = %.2f mm), ' ...
        'holes collide; use at most %d outer holes per nozzle. '], msg, so*1e3, need*1e3, dh*1e3, CombustorCore.max_holes(Nnoz, rLo, need));
end
if si < need
    msg = sprintf(['%sInner liner: centre-to-centre distance %.2f mm < minimum %.2f mm (d_h = %.2f mm), ' ...
        'holes collide; use at most %d inner holes per nozzle. '], msg, si*1e3, need*1e3, dh*1e3, CombustorCore.max_holes(Nnoz, rLi, need));
end
if ~isempty(msg), error('%s', strtrim(msg)); end
end



function [no, ni, ok] = auto_hole_split(Nreq, Nnoz, rLo, rLi, need, dh)
% start at no = ceil(N/2) outer, N - no inner and shift one hole at a time
% from the crowded wall to the other until every check passes
no = max(1, min(Nreq - 1, ceil(Nreq/2)));
visited = [];  ok = false;  ni = Nreq - no;
fprintf('    automatic split, start: outer = %d, inner = %d\n', no, ni);
for it = 1:Nreq + 2
    ni = Nreq - no;  visited(end+1) = no;                                    %#ok<AGROW>
    so = CombustorCore.hole_spacing(no, Nnoz, rLo);  si = CombustorCore.hole_spacing(ni, Nnoz, rLi);
    failO = so < need;  failI = si < need;
    fprintf('      iter %2d: outer = %d (%.2f mm), inner = %d (%.2f mm)  %s\n', it, no, so*1e3, ni, si*1e3, ...
        CombustorCore.ternary(failO || failI, 'FAIL', 'ok'));
    if ~failO && ~failI
        try
            CombustorCore.check_hole_split(no, ni, Nreq, Nnoz, rLo, rLi, need, dh);
            ok = true;  return
        catch ME
            fprintf('    ERROR: %s\n', ME.message);  return
        end
    end
    if failO && failI
        fprintf('    ERROR: %d holes per nozzle cannot fit on either wall at d_h = %.2f mm; reduce the count or hole size.\n', Nreq, dh*1e3);
        return
    elseif failI, nxt = no + 1;
    else,         nxt = no - 1;
    end
    if nxt < 1 || nxt > Nreq - 1 || any(visited == nxt)
        fprintf('    ERROR: no outer/inner split of %d holes per nozzle satisfies the spacing limit.\n', Nreq);
        return
    end
    no = nxt;
end
end



function s = hole_spacing(n, Nnoz, r)
% centre-to-centre (chord) distance between neighbouring holes on a wall of radius r
% carrying n holes per nozzle, i.e. Nnoz*n holes around the annulus
if n < 1, s = inf; else, s = 2*r*sin(pi/(Nnoz*n)); end
end



function n = max_holes(Nnoz, r, need)
% largest number of holes per nozzle on this wall that still respects the spacing
x = need/(2*r);
if x >= 1, n = 0; else, n = floor(pi/(Nnoz*asin(x))); end
end



function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end



function n = sec_total(Hs)
% secondary holes total used on figures: designer value when available
if isfield(Hs, 'NtotDesign'), n = Hs.NtotDesign; else, n = round(Hs.Ntot); end
end



function k = hole_kspace()
% minimum centre-to-centre distance in hole diameters (1.0 = holes just touch,
% 0.5 = the "radius" rule)
k = 1.0;
end



function L = feasible_splits(Nreq, Nnoz, rLo, rLi, need)
% all outer-hole counts (per nozzle) for which BOTH walls respect the spacing limit
L = [];
for no = 1:Nreq - 1
    if CombustorCore.hole_spacing(no, Nnoz, rLo) >= need && CombustorCore.hole_spacing(Nreq - no, Nnoz, rLi) >= need
        L(end+1) = no;                                                       %#ok<AGROW>
    end
end
end



function secondary_feasibility_gate(Hs, Nnoz, rLo, rLi, I, P, C)
% If no outer/inner split can respect the spacing limit, hand over to the
% designer: raise HL or reduce the number of holes through design parameters.
Nreq = max(2, round(Hs.Nper));
need = CombustorCore.hole_kspace()*Hs.dh;
if ~isempty(CombustorCore.feasible_splits(Nreq, Nnoz, rLo, rLi, need)), return; end
CombustorCore.ctx_store('set', struct('I', I, 'P', P, 'C', C));
error('Combustor:SecondaryInfeasible', ...
    'No outer/inner split of %d secondary holes per nozzle respects the spacing limit.', Nreq);
end



function out = ctx_store(op, ctx)
persistent S
if strcmp(op, 'set'), S = ctx; out = []; else, out = S; end
end



function out = ask_cache(op, key, val)
% stored answers: lets the main-burner procedure be re-run silently with the
% earlier answers while only the parameter chosen by the designer changes
persistent vals replay
if isempty(vals), vals = struct(); end
if isempty(replay), replay = false; end
out = [];
switch op
    case 'reset',  vals = struct(); replay = false;
    case 'replay', replay = logical(key);
    case 'has',    out = replay && isfield(vals, key);
    case 'get'
        if isfield(vals, key), out = vals.(key); end
    case 'set'
        if isempty(val)
            if isfield(vals, key), vals = rmfield(vals, key); end
        else
            vals.(key) = val;
        end
end
end



function R = sec_model(I, P, C)
% Quiet replica of Steps 2, 4, 5 and 7 (no prompts): liner height HL and the
% secondary-hole count for a set of DESIGN parameters P.  Used to find which
% parameters influence HL / number of holes and to propose values.
R = struct('valid', false, 'msg', '', 'HL', NaN, 'alpha', NaN, 'H32', NaN, 'Nnoz', NaN, ...
    'Ntot', NaN, 'Nreq', NaN, 'dh', NaN, 'need', NaN, 'feasible', false, ...
    'margin', -inf, 'maxO', 0, 'maxI', 0);
try
    [~, ro31] = CombustorCore.annulus(I.A31, I.rm31);
    [~, ro4]  = CombustorCore.annulus(I.A4,  I.rm4);
    switch P.lay
        case 1,    ro32 = ro31;
        case 2,    ro32 = ro4;
        otherwise, ro32 = P.ro32;
    end
    if ~isfinite(ro32) || ro32^2 <= I.A32/pi, error('ro3.2 is too small for the reference area A3.2.'); end
    ri32 = sqrt(ro32^2 - I.A32/pi);  H32 = ro32 - ri32;  rm32 = (ro32 + ri32)/2;
    Nnoz = round((4*pi^2/I.A32)*rm32^2);
    phi4 = I.mdotf/(C.fst*I.mdot31);
    dTmax = (I.Tt4 - I.Tt31)/phi4;
    if ~(P.phi_pz > 0) || ~(P.eps_pz > 0 && P.eps_pz < 1), error('Need phi_pz > 0 and 0 < eps_pz < 1.'); end
    if ~(P.ksec > 0), error('The penetration divisor k must be positive.'); end
    if ~ismember(P.coolType, [1 2]), error('Cooling type must be 1 or 2.'); end
    Tg = I.Tt31 + P.phi_pz*P.eps_pz*dTmax;
    phi_sz = (Tg - I.Tt31)/dTmax;
    mu_pz = phi4/P.phi_pz;
    mu_sz = phi4/phi_sz - mu_pz;
    if Tg <= P.Tc || Tg <= P.Tm, error('Tg must exceed Tm and Tc.'); end
    epsc = (Tg - P.Tm)/(Tg - P.Tc);
    if epsc >= 1, error('Cooling effectiveness must be below 1 (Tm > Tc).'); end
    mu_c = CombustorCore.cool_fraction(epsc, P.coolType);
    mu_dz = 1 - (mu_pz + mu_sz + mu_c);
    if mu_sz <= 0, error('Secondary air fraction is not positive.'); end
    if mu_dz < 0, error('Dilution air fraction would be negative.'); end
    muA = mu_sz + mu_dz;
    dPq = (I.Pt32 - I.Pt4)/(I.Pt32 - I.P32);
    alpha = 1 - muA^(2/3)/dPq^(1/3);
    if ~(alpha > 0 && alpha < 1), error('alpha_opt is outside (0,1).'); end
    HL = alpha*H32;
    rLo = rm32 + HL/2;  rLi = rm32 - HL/2;
    if rLi <= 0, error('Liner inner radius is not positive.'); end
    tg = Tg/I.Tt32;
    Ur = I.M32*sqrt(1.4*C.Ra*I.Tt32);
    rho_r = I.mdot31/(I.A32*Ur);
    Vj = Ur*sqrt(dPq);
    qA_s = (muA/(1 - alpha))^2;
    qL_s = tg*(mu_pz/alpha)^2;
    Hs = CombustorCore.jet_holes(dPq, qA_s, qL_s, HL, P.ksec, mu_sz*I.mdot31, rho_r, Vj, 0.64, Nnoz);
    if ~isreal(Hs.Ntot) || ~isfinite(Hs.Ntot) || Hs.Ntot <= 0, error('Hole count is not real/positive.'); end
    Nreq = max(2, round(Hs.Nper));
    need = CombustorCore.hole_kspace()*Hs.dh;
    R.maxO = CombustorCore.max_holes(Nnoz, rLo, need);
    R.maxI = CombustorCore.max_holes(Nnoz, rLi, need);
    R.feasible = ~isempty(CombustorCore.feasible_splits(Nreq, Nnoz, rLo, rLi, need));
    R.margin = R.maxO + R.maxI - Nreq;
    R.HL = HL;  R.alpha = alpha;  R.H32 = H32;  R.Nnoz = Nnoz;
    R.Ntot = Hs.Ntot;  R.Nreq = Nreq;  R.dh = Hs.dh;  R.need = need;
    R.valid = true;
catch ME
    R.msg = ME.message;
end
end



function P = apply_param(P, id, v)
if strcmp(id, 'ro32'), P.lay = 3; P.ro32 = v; else, P.(id) = v; end
end



function s = goal_score(R, base, goal)
% > 0 means the change helps the chosen remedy
if ~R.valid
    s = -inf;
elseif goal == 1
    s = R.HL/base.HL - 1;
else
    s = 1 - R.Ntot/base.Ntot;
end
end



function txt = param_note(id)
switch id
    case 'ro32',     txt = 'outer casing radius at 3.2 (Design A/B/custom): H3.2 = ro - sqrt(ro^2 - A3.2/pi); also changes Nnoz and diffuser length';
    case 'phi_pz',   txt = 'primary-zone equivalence ratio: sets primary air mu_pz = phi4/phi_pz and the gas temperature Tg';
    case 'eps_pz',   txt = 'primary-zone combustion-efficiency target: sets Tg and the secondary air mu_sz';
    case 'Tm',       txt = 'liner metal temperature: sets the cooling air mu_c (affects the air left for the annulus)';
    case 'Tc',       txt = 'cooling-air temperature: sets the cooling effectiveness and the cooling air mu_c';
    case 'coolType', txt = 'liner cooling method (film uses more air than effusion)';
    case 'ksec',     txt = 'secondary-jet penetration divisor, Ymax = HL/k (book 4; dilution uses 3): holes scale with k^2';
    otherwise,       txt = '';
end
end



function cand = secondary_candidates(I, P, C, base, goal, allowAll)
% every design parameter that influences HL / the number of secondary holes,
% with the direction in which it must move and the predicted effect of a 5 % step
items = { ...
    'ro32',     'outer casing radius ro3.2 [m]',                      P.ro32,      'c'; ...
    'phi_pz',   'primary-zone equivalence ratio phi_pz [-]',          P.phi_pz,    'c'; ...
    'eps_pz',   'primary-zone combustion efficiency eps_pz [-]',      P.eps_pz,    'c'; ...
    'Tm',       'liner metal temperature Tm [K]',                     P.Tm,        'c'; ...
    'Tc',       'cooling-air temperature Tc [K]',                     P.Tc,        'c'; ...
    'coolType', 'liner cooling type [1 = film, 2 = effusion]',        P.coolType,  'd'; ...
    'ksec',     'secondary-jet penetration divisor k (Ymax = HL/k)',  P.ksec,      'c'};
cand = struct('id', {}, 'label', {}, 'cur', {}, 'dir', {}, 'hint', {}, ...
              'effHL', {}, 'effN', {}, 'suggest', {}, 'sugOK', {});
for k = 1:size(items, 1)
    id = items{k, 1};  v0 = items{k, 3};  kind = items{k, 4};
    dir = 1;  effHL = NaN;  effN = NaN;  sug = v0;  sugOK = false;
    if base.valid
        if kind == 'c'
            Ru = CombustorCore.sec_model(I, CombustorCore.apply_param(P, id, v0*1.05), C);
            Rd = CombustorCore.sec_model(I, CombustorCore.apply_param(P, id, v0*0.95), C);
            su = CombustorCore.goal_score(Ru, base, goal);  sd = CombustorCore.goal_score(Rd, base, goal);
            if su >= sd, dir = 1; Rb = Ru; sb = su; else, dir = -1; Rb = Rd; sb = sd; end
        else
            Rb = CombustorCore.sec_model(I, CombustorCore.apply_param(P, id, 3 - v0), C);
            dir = 0;  sb = CombustorCore.goal_score(Rb, base, goal);
        end
        if ~(sb > 1e-6) && ~allowAll, continue; end            % parameter does not help this remedy
        if Rb.valid
            effHL = (Rb.HL/base.HL - 1)*100;
            effN  = (Rb.Ntot/base.Ntot - 1)*100;
        end
        if dir == 0
            sug = 3 - v0;  sugOK = Rb.valid && Rb.feasible;
        elseif sb > 0
            bestM = -inf;
            for j = 1:80                                         % walk in the hinted direction, 1 % steps
                vj = v0*(1 + dir*0.01*j);
                Rj = CombustorCore.sec_model(I, CombustorCore.apply_param(P, id, vj), C);
                if ~Rj.valid, break; end
                if Rj.margin > bestM, bestM = Rj.margin; sug = vj; end
                if Rj.feasible, sug = vj; sugOK = true; break; end
            end
        else
            sug = v0*(1 + 0.1*dir);
        end
    elseif kind == 'd'
        dir = 0;  sug = 3 - v0;
    end
    if dir == 1,      hint = 'INCREASE';
    elseif dir == -1, hint = 'DECREASE';
    else,             hint = sprintf('SWITCH to %d', 3 - v0);
    end
    cand(end+1) = struct('id', id, 'label', items{k, 2}, 'cur', v0, 'dir', dir, 'hint', hint, ...
        'effHL', effHL, 'effN', effN, 'suggest', sug, 'sugOK', sugOK);       %#ok<AGROW>
end
end



function last = resolve_secondary_infeasible(ctx)
% Two-level selection when the secondary holes cannot be placed:
%   level 1: increase HL  or  decrease the number of secondary holes
%   level 2: which design parameter to change (hint = direction), new value
I = ctx.I;  P = ctx.P;  C = ctx.C;
base = CombustorCore.sec_model(I, P, C);
fprintf('\n    ================ SECONDARY HOLES CANNOT BE PLACED ================\n');
if base.valid
    fprintf('    liner height HL = %.2f mm (alpha = %.4f, H3.2 = %.2f mm), nozzles = %d\n', ...
        base.HL*1e3, base.alpha, base.H32*1e3, base.Nnoz);
    fprintf('    calculated secondary holes = %.1f total = %.2f per nozzle -> %d per nozzle used\n', ...
        base.Ntot, base.Ntot/base.Nnoz, base.Nreq);
    fprintf('    hole diameter d_h = %.3f mm -> minimum centre-to-centre distance %.3f mm\n', base.dh*1e3, base.need*1e3);
    fprintf('    most holes that fit per nozzle: outer %d + inner %d = %d  <  required %d\n', ...
        base.maxO, base.maxI, base.maxO + base.maxI, base.Nreq);
else
    fprintf('    (the quick model cannot evaluate the present design: %s)\n', base.msg);
end
fprintf('    HL = alpha*H3.2,  alpha = 1 - muA^(2/3)/(dPt/q)^(1/3),  muA = 1 - mu_pz - mu_c\n');
fprintf('    holes N = mu_sz*A3.2/(sqrt(dPt/q)*Aj),  Aj ~ (HL/k)^2  ->  bigger HL or fewer holes both open up the spacing.\n');
fprintf('    Fixed by the engine cycle and therefore not offered: Pt3.2, P3.2, Pt4, Tt, mass flows, A3.2.\n');

goal = 0;  nEmpty = 0;  cand = [];
while goal == 0
    fprintf('\n    Remedy options:\n');
    fprintf('      1 = INCREASE the liner height HL      (larger jets, d_j ~ HL: fewer and wider-spaced holes)\n');
    fprintf('      2 = DECREASE the number of secondary holes\n');
    try
        g = CombustorCore.ask_live('Select remedy (1 or 2)', 1);
        if ~ismember(g, [1 2]), error('Select 1 or 2.'); end
    catch ME
        fprintf('    ERROR: %s\n', ME.message);
        continue
    end
    cand = CombustorCore.secondary_candidates(I, P, C, base, g, nEmpty >= 2);
    if isempty(cand)
        nEmpty = nEmpty + 1;
        fprintf('    No design parameter improves this remedy from the present design; choose again.\n');
        continue
    end
    goal = g;
end

if goal == 1
    fprintf('\n    Parameters influencing HL (a 5 %% step in the hinted direction is evaluated):\n');
else
    fprintf('\n    Parameters influencing the number of secondary holes (a 5 %% step in the hinted direction is evaluated):\n');
end
fprintf('    %-3s %-52s %12s  %-12s %10s %10s   %s\n', '#', 'parameter', 'current', 'hint', 'dHL [%]', 'dHoles [%]', 'suggested value');
for k = 1:numel(cand)
    c = cand(k);
    if c.sugOK, tag = '(feasible)'; else, tag = '(best found, still infeasible)'; end
    fprintf('    %-3d %-52s %12.5g  %-12s %10.2f %10.2f   %.5g %s\n', k, c.label, c.cur, c.hint, c.effHL, c.effN, c.suggest, tag);
end
fprintf('\n');
for k = 1:numel(cand)
    fprintf('      %d: %s\n', k, CombustorCore.param_note(cand(k).id));
end

sel = 0;
while sel == 0
    try
        s = CombustorCore.ask_live('Choose the parameter to change (number)', 1);
        if s ~= round(s) || s < 1 || s > numel(cand), error('Enter a number between 1 and %d.', numel(cand)); end
        sel = s;
    catch ME
        fprintf('    ERROR: %s\n', ME.message);
    end
end
c = cand(sel);
done = false;
while ~done
    try
        v = CombustorCore.ask_live(sprintf('New value of %s', c.label), c.suggest);
        if strcmp(c.id, 'coolType') && ~ismember(v, [1 2]), error('Cooling type must be 1 or 2.'); end
        R2 = CombustorCore.sec_model(I, CombustorCore.apply_param(P, c.id, v), C);
        if ~R2.valid, error('This value is not admissible: %s', R2.msg); end
        fprintf('    prediction: HL = %.2f mm, holes = %.1f (%d per nozzle), space for %d, %s\n', ...
            R2.HL*1e3, R2.Ntot, R2.Nreq, R2.maxO + R2.maxI, CombustorCore.ternary(R2.feasible, 'a feasible split exists', 'still infeasible - the loop repeats'));
        done = true;
    catch ME
        fprintf('    ERROR: %s\n', ME.message);
        fprintf('    Please enter a rational value.\n');
    end
end
if strcmp(c.id, 'ro32')
    last.keys = {'lay', 'ro32'};
    last.old  = {CombustorCore.ask_cache('get', 'lay'), CombustorCore.ask_cache('get', 'ro32')};
    CombustorCore.ask_cache('set', 'lay', 3);  CombustorCore.ask_cache('set', 'ro32', v);
else
    last.keys = {c.id};
    last.old  = {CombustorCore.ask_cache('get', c.id)};
    CombustorCore.ask_cache('set', c.id, v);
end
fprintf('    Re-running the design with %s = %.5g (all other answers kept)...\n', c.id, v);
end


    end
end
