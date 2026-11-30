classdef CombustorGeometry3D
    methods (Static)

function draw_3d_views(R, ang)
% ang = revolve angle in degrees (0 < ang <= 360); asked from the designer if not given
if nargin < 2 || isempty(ang)
    ang = CombustorGeometry3D.ask_revolve_angle();
end
if ~isnumeric(ang) || ~isscalar(ang) || ~isfinite(ang) || ang <= 0 || ang > 360
    error('Revolve angle must be a number in (0, 360] degrees.');
end
if isfield(R, 'main')
    CombustorGeometry3D.fig_3d_main(R.main, ang);
end
if isfield(R, 'ab')
    CombustorGeometry3D.fig_3d_ab(R.ab, ang);
end
end



function ang = ask_revolve_angle()
fprintf('\n--- 3-D revolve view ---\n');
fprintf('    360 = full annular chamber, 180 = half, 90 = quarter (cut-away),\n');
fprintf('    or 360/Nnoz to see a single nozzle sector.\n');
while true
    try
        ang = CombustorCore.ask_live('Revolve angle [deg] (0 < angle <= 360)', 360);
        if ang <= 0 || ang > 360
            error('Revolve angle must be in (0, 360].');
        end
        break
    catch ME
        fprintf('    ERROR: %s\n', ME.message);
        fprintf('    Please enter an angle between 0 and 360.\n');
    end
end
end



function h = revolve_poly(ax, P, ang, col, alpha, edgeCol)
% revolve the (x, r) polyline P [mm] about the x axis through ang degrees
Nph = max(6, ceil(ang/2)) + 1;
phi = linspace(0, ang, Nph)*pi/180;
X = repmat(P(:,1), 1, Nph);
Rr = repmat(P(:,2), 1, Nph);
PH = repmat(phi, size(P,1), 1);
h = surf(ax, X, Rr.*cos(PH), Rr.*sin(PH), 'FaceColor', col, 'FaceAlpha', alpha, ...
    'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'SpecularStrength', 0.15);
if ~isempty(edgeCol) && ang < 360          % section outline on both cut faces
    for p = [0 ang]*pi/180
        plot3(ax, P(:,1), P(:,2)*cos(p), P(:,2)*sin(p), '-', 'Color', edgeCol, 'LineWidth', 1.1);
    end
end
end



function hs = revolve_segments(ax, P, ang, col, alpha, edgeCol)
% revolve every NaN-separated polyline in P
nanr = [0; find(isnan(P(:,1))); size(P,1) + 1];
hs = [];
for i = 1:numel(nanr) - 1
    S = P(nanr(i) + 1:nanr(i+1) - 1, :);
    if size(S,1) >= 2
        hs(end+1) = CombustorGeometry3D.revolve_poly(ax, S, ang, col, alpha, edgeCol); %#ok<AGROW>
    end
end
end



function h = nozzle_cyl(ax, x0, rm, rt, rh, Lsw, Nnoz, ang, col)
% swirler per nozzle pitch: outer cylinder (tip radius rt), hub cylinder (rh), axial length Lsw
% placed upstream of the dome (x0 - Lsw ... x0), kept inside the revolve angle
pitch = 360/Nnoz;
[cx, cy, cz] = cylinder(1, 24);
h = [];
for k = 0:Nnoz - 1
    pc = k*pitch;
    if pc > ang + 1e-9
        continue
    end
    ph = pc*pi/180;
    X = x0 - Lsw + Lsw*cz;
    hk = surf(ax, X, rm*cos(ph) + rt*cx, rm*sin(ph) + rt*cy, 'FaceColor', col, ...
        'EdgeColor', 'none', 'FaceAlpha', 0.6, 'FaceLighting', 'gouraud');
    surf(ax, X, rm*cos(ph) + rh*cx, rm*sin(ph) + rh*cy, 'FaceColor', [0.2 0.2 0.2], ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud');
    if isempty(h), h = hk; end
end
end



function XYZ = hole_ring_3d(x0, rw, nPer, Nnoz, dh, ang)
% hole outlines of one row on a liner wall (mm), NaN separated, nPer holes per nozzle pitch
pitch = 360/Nnoz;
t = linspace(0, 2*pi, 25);
a = dh/2;
XYZ = [];
for k = 0:Nnoz - 1
    for j = 1:nPer
        pc = k*pitch + (j - 0.5)/nPer*pitch;       % same circumferential layout as the hole-layout figure
        if pc > ang
            continue
        end
        ph = pc*pi/180 + a*sin(t(:))/rw;
        XYZ = [XYZ; x0 + a*cos(t(:)), rw*cos(ph), rw*sin(ph); NaN NaN NaN]; %#ok<AGROW>
    end
end
if isempty(XYZ)
    XYZ = NaN(1, 3);
end
end



function style_3d(fh, ax, ttl)
set(fh, 'CurrentAxes', ax);
axis(ax, 'equal'); grid(ax, 'on'); box(ax, 'on');
xlabel(ax, 'x [mm]  (axis of revolution)'); ylabel(ax, 'y [mm]'); zlabel(ax, 'z [mm]');
view(ax, [-38 24]);
camlight('headlight'); lighting gouraud;
title(ax, ttl);
rotate3d(fh, 'on');
end



function fig_3d_main(M, ang)
r = M.res; G = M.geo; Hs = M.holes_sec; Hd = M.holes_dil;
fh = CombustorPlot.newfig('Main burner - 3-D revolve', 1300, 720);
ax = axes('Parent', fh); hold(ax, 'on');
eg = [0.15 0.15 0.15];
cCas = [0.55 0.60 0.68];  cLin = [0.95 0.62 0.22];  cDom = [0.80 0.45 0.15];
% casings (outer and inner)
hC = CombustorGeometry3D.revolve_poly(ax, G.outer, ang, cCas, 0.15, eg);
CombustorGeometry3D.revolve_poly(ax, G.inner, ang, cCas, 0.15, eg);
% flame tube: liner + transition duct to station 4
hL = CombustorGeometry3D.revolve_poly(ax, [G.liner_o; G.trans_o(2,:)], ang, cLin, 0.45, eg);
CombustorGeometry3D.revolve_poly(ax, [G.liner_i; G.trans_i(2,:)], ang, cLin, 0.45, eg);
CombustorGeometry3D.revolve_poly(ax, G.dome, ang, cDom, 0.85, eg);            % dome at the liner nose
CombustorGeometry3D.revolve_poly(ax, G.splitter, ang, [0.4 0.4 0.4], 0.5, eg); % diffuser splitter
% swirlers / fuel nozzles, one per pitch
hN = CombustorGeometry3D.nozzle_cyl(ax, G.nozzle(1), G.nozzle(2), r.rt*1e3, r.rh*1e3, r.Lsw*1e3, r.Nnoz, ang, [0.25 0.45 0.85]);
% secondary and dilution holes
if isfield(Hs, 'nOut'), noW = [Hs.nOut Hs.nInn]; else, noW = max(1, round(Hs.Nper/2))*[1 1]; end
nd = max(1, round(Hd.Nper/2));
rLo = r.rLo*1e3; rLi = r.rLi*1e3;
Xs = [CombustorGeometry3D.hole_ring_3d(G.x_sec, rLo, noW(1), r.Nnoz, Hs.dh*1e3, ang); CombustorGeometry3D.hole_ring_3d(G.x_sec, rLi, noW(2), r.Nnoz, Hs.dh*1e3, ang)];
Xd = [CombustorGeometry3D.hole_ring_3d(G.x_dil, rLo, nd, r.Nnoz, Hd.dh*1e3, ang); CombustorGeometry3D.hole_ring_3d(G.x_dil, rLi, nd, r.Nnoz, Hd.dh*1e3, ang)];
hS = plot3(ax, Xs(:,1), Xs(:,2), Xs(:,3), '-', 'Color', [0.8 0.1 0.1], 'LineWidth', 1.3);
hD = plot3(ax, Xd(:,1), Xd(:,2), Xd(:,3), '-', 'Color', [0 0.5 0.2], 'LineWidth', 1.3);
legend(ax, [hC hL hN hS hD], {'casings', 'liner + transition duct', 'swirler / nozzle', ...
    'secondary holes', 'dilution holes'}, 'Location', 'eastoutside');
CombustorGeometry3D.style_3d(fh, ax, sprintf('Main burner 3-D: revolve angle = %.4g deg,  N_{noz} = %d,  L_{liner} = %.1f mm', ...
    ang, r.Nnoz, r.Lliner*1e3));
CombustorPlot.savepng(fh, 'fig_3d_main_burner');
end



function fig_3d_ab(A, ang)
r = A.res; G = A.geo;
useNoMix = false;
if ~isempty(A.nomix) && isfield(G, 'nm_slip')
    try
        useNoMix = CombustorCore.ask_live('Afterburner flameholders: 1 = mixed design, 2 = alternate no-mix', 1) == 2;
    catch ME
        fprintf('    ERROR: %s  -> mixed design used.\n', ME.message);
    end
end
fh = CombustorPlot.newfig('Afterburner - 3-D revolve', 1400, 720);
ax = axes('Parent', fh); hold(ax, 'on');
eg = [0.15 0.15 0.15];
cCas = [0.55 0.60 0.68];  cHub = [0.75 0.75 0.75];  cGut = [0.85 0.15 0.15];
hC = CombustorGeometry3D.revolve_poly(ax, G.outer, ang, cCas, 0.15, eg);
% centre body: core-duct inner wall, diffuser cone and dump face
hub = [G.core_inner(1,1) 0; G.core_inner; G.inner(2:4,:)];
hH = CombustorGeometry3D.revolve_poly(ax, hub, ang, cHub, 0.95, eg);
CombustorGeometry3D.revolve_poly(ax, G.bypass_split, ang, [0.4 0.4 0.4], 0.45, eg);
if useNoMix
    CombustorGeometry3D.revolve_poly(ax, G.nm_slip, ang, [0.1 0.4 0.8], 0.35, eg);
    hG = CombustorGeometry3D.revolve_segments(ax, G.nm_gutters, ang, cGut, 0.9, eg);
    gl = 'vee-gutters (no-mix)';
else
    hG = CombustorGeometry3D.revolve_segments(ax, G.gutters, ang, cGut, 0.9, eg);
    gl = sprintf('vee-gutter rings (%d)', r.Nr);
end
legend(ax, [hC hH hG(1)], {'outer wall', 'centre body / diffuser', gl}, 'Location', 'eastoutside');
CombustorGeometry3D.style_3d(fh, ax, sprintf('Afterburner 3-D: revolve angle = %.4g deg,  total length %.0f mm', ang, r.Ltotal*1e3));
CombustorPlot.savepng(fh, 'ab_fig_3d');
end
    end
end
