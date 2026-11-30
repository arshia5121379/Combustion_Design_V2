function Combustor_Design(varargin)
% 3-D revolve view only, from saved results:  Combustor_Design('3d')  or  Combustor_Design('3d', 270)
if nargin >= 1 && strcmpi(varargin{1}, '3d')
    S3 = load('Combustor_Results.mat', 'R');
    close all;
    Geometry3D.draw_3d_views(S3.R, varargin{2:end});
    return
end
%COMBUSTOR_DESIGN  Preliminary design of a main burner and/or afterburner.
%
%  Usage:  Combustor_Design
%          then choose 1 (main burner), 2 (afterburner) or 3 (both).
%          Press ENTER at any prompt to accept the default (book example, SI).
%
%  Outputs: console report, figures, Combustor_Results.mat,
%           Combustor_Geometry.csv (x,r of every part, mm),
%           Combustor_Report.txt.
clc; close all;
fprintf('======================================================================\n');
fprintf('  COMBUSTOR DESIGN TOOL  -  Aircraft Engine Design (2nd ed.)\n');
fprintf('======================================================================\n');
fprintf('  Select burner type:\n');
fprintf('     1 = main burner only\n');
fprintf('     2 = afterburner only\n');
fprintf('     3 = both (same design point)\n');
mode = Core.ask('Mode [1/2/3]', 3);
if ~ismember(mode, [1 2 3])
    error('Mode must be 1, 2 or 3.');
end
R = struct('mode', mode);
if mode ~= 2
    R.main = Main.design_main_burner();
end
if mode ~= 1
    R.ab = Afterburner.design_afterburner(R);
end
Plot.prop_store(R);
Plot.plot_results(R);
Export.export_results(R);
fprintf('\nFinished. Figures drawn. Files: Combustor_Results.mat, ');
fprintf('Combustor_Geometry.csv, Combustor_Report.txt\n');
end

%% ======================================================================
%%  UTILITIES
%% ======================================================================
