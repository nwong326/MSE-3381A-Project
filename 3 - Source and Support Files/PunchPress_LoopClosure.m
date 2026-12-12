%% MME 3381 (2026-27) - Team 15 - Punch-press offset crank-slider
%  Analytical / computational loop-closure analysis (Chapter 7)
%
%  Computes the position, velocity and acceleration of the punch tip C over a
%  complete crank revolution, evaluates the values at theta2 = 0 deg, the
%  extreme positions, timing ratio and punch velocity at stock contact, and
%  (optionally) superimposes the SolidWorks Motion results and quantifies the
%  discrepancies.
%
%  FRAME (same as SolidWorks): origin at fixed crank pivot O, +x to the right,
%  +y upward. Slider (punch) line of motion is the vertical line x = r1.
%  theta2 is measured counter-clockwise from +x. Y_C < 0 (punch below O);
%  S = -Y_C is the downward distance used in the report.
%
%  Vector loop:   r2*e^(i*th2) + r3*e^(i*th3) = r1 + i*yB
%    x:  r2*cos(th2) + r3*cos(th3) = r1
%    y:  r2*sin(th2) + r3*sin(th3) = yB          (yB < 0, so sin(th3) < 0)
%  Velocity (d/dt, w2 = dth2/dt):
%    x:  -r2*w2*sin(th2) - r3*w3*sin(th3) = 0
%    y:   r2*w2*cos(th2) + r3*w3*cos(th3) = vB
%  Acceleration (a2 = dw2/dt):
%    x:  -r2*a2*sin(th2) - r2*w2^2*cos(th2) - r3*a3*sin(th3) - r3*w3^2*cos(th3) = 0
%    y:   r2*a2*cos(th2) - r2*w2^2*sin(th2) + r3*a3*cos(th3) - r3*w3^2*sin(th3) = aB
%  Punch tip C is rigidly attached to the slider: Y_C = yB - BC, vC = vB, aC = aB.
%
%  SolidWorks overlay: each SolidWorks Motion plot of the punch tip is exported
%  (right-click plot > Export to CSV) as columns [Frame, Time, Value]. Set
%  swDispFile (Linear Displacement, mm) and, if available, swVelFile (Linear
%  Velocity, mm/s) and swAccFile (Linear Acceleration, mm/s^2). If the velocity
%  or acceleration export is missing, it is obtained from the SolidWorks
%  displacement by spectral (Fourier) differentiation, which is exact for this
%  periodic motion and filters the 0.01 mm rounding of the exported values.

clear; clc; close all;

%% ---------------- Design parameters (mm, rad, s) ----------------
r1  = 10;      % slider eccentricity (offset of punch line from O), mm
r2  = 100;     % crank length O-A, mm
r3  = 600;     % connecting rod A-B, mm
BC  = 100;     % slider joint B to punch tip C, mm
h   = 10;      % stock thickness, mm
Ss  = 750;     % O to top of stock (downward), mm
Sf  = Ss + h;  % O to bottom of stock, mm
rpm = 100;     % crank speed
dir = -1;      % +1 = crank turns CCW (spec Fig. 1b, graphical analysis),
               % -1 = CW. Must match the SolidWorks motor direction
               % The SolidWorks study (SW_PunchTip_Displacement_100rpm.csv) is CW:
               % position fit RMS 0.003 mm for CW vs 0.199 mm for CCW.
w2  = dir*rpm*2*pi/60;   % rad/s (constant)
a2  = 0;                 % rad/s^2

here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
swDispFile = fullfile(here, 'SW_PunchTip_Displacement_100rpm_full.csv'); % '' = no overlay
%            (full precision; SW_PunchTip_Displacement_100rpm.csv is the same data rounded to 0.01 mm)
swVelFile  = fullfile(here, 'SW_PunchTip_Velocity_100rpm.csv');      % '' = differentiate displacement
swAccFile  = fullfile(here, 'SW_PunchTip_Acceleration_100rpm.csv');  % '' = differentiate displacement
nHarm      = 4;    % harmonics kept when differentiating: harmonics 5+ of the SW
                   % displacement are < 1e-3 mm, i.e. export rounding (0.01 mm)

%% ---------------- Loop-closure solution ----------------
kin = @(th2) loopClosure(th2, r1, r2, r3, BC, w2, a2);

th2 = linspace(0, 2*pi, 3601);           % 0.1 deg resolution
[Yc, Vc, Ac, th3, w3, a3] = kin(th2);

%% Values at theta2 = 0 deg (graphical-method check point)
[Y0, V0, A0, th30, w30, a30] = kin(0);
fprintf('=== theta2 = 0 deg (w2 = %+.4f rad/s) ===\n', w2);
fprintf('S  = %9.3f mm (Y_C = %9.3f mm)\n', -Y0, Y0);
fprintf('vC = %+9.3f mm/s   aC = %+10.3f mm/s^2\n', V0, A0);
fprintf('th3 = %.4f deg, w3 = %.4f rad/s, a3 = %.4f rad/s^2\n\n', rad2deg(th30), w30, a30);

%% Extreme positions, stroke, penetration
Smax = sqrt((r3+r2)^2 - r1^2) + BC;              % links extended (bottom)
Smin = sqrt((r3-r2)^2 - r1^2) + BC;              % links folded  (top)
thBot = mod(atan2(-sqrt((r3+r2)^2-r1^2), r1), 2*pi);
thTop = mod(atan2( sqrt((r3-r2)^2-r1^2), -r1), 2*pi);
L = Smax - Smin;  P = Smax - Sf;
fprintf('=== Extremes ===\nSmin = %.3f mm @ th2 = %.3f deg\nSmax = %.3f mm @ th2 = %.3f deg\n', ...
        Smin, rad2deg(thTop), Smax, rad2deg(thBot));
fprintf('Stroke L = %.3f mm (%.2f h), penetration P = %.3f mm (%.2f h)\n', L, L/h, P, P/h);

%% Timing ratio (Q = return-stroke time / punching-stroke time)
if w2 > 0
    dPunch = mod(thBot - thTop, 2*pi);   % CCW from top to bottom
else
    dPunch = mod(thTop - thBot, 2*pi);   % CW  from top to bottom
end
dReturn = 2*pi - dPunch;
Q = dReturn/dPunch;
fprintf('Punch stroke: %.3f deg (%.5f s), return: %.3f deg (%.5f s), Q = %.4f\n\n', ...
        rad2deg(dPunch), dPunch/abs(w2), rad2deg(dReturn), dReturn/abs(w2), Q);

%% Peak values over the cycle
[vmax,i1] = max(Vc); [vmin,i2] = min(Vc); [amax,i3] = max(Ac); [amin,i4] = min(Ac);
fprintf('=== Peaks ===\nvmax = %+.3f mm/s @ %.1f deg, vmin = %+.3f mm/s @ %.1f deg\n', ...
        vmax, rad2deg(th2(i1)), vmin, rad2deg(th2(i2)));
fprintf('amax = %+.3f mm/s^2 @ %.1f deg, amin = %+.3f mm/s^2 @ %.1f deg\n\n', ...
        amax, rad2deg(th2(i3)), amin, rad2deg(th2(i4)));

%% Punch velocity at first contact with the stock (downstroke, S = Ss)
thD = thTop + sign(w2)*linspace(0, dPunch, 200001);   % downstroke only
[YD, VD] = kin(thD);
[~,k] = min(abs(-YD - Ss));
fprintf('=== Stock contact ===\nS = Ss = %.1f mm at th2 = %.3f deg: vC = %+.2f mm/s (|v| = %.4f m/s)\n', ...
        Ss, mod(rad2deg(thD(k)),360), VD(k), abs(VD(k))/1000);
fprintf('Crank speed needed for 1 m/s with this geometry: %.2f rpm\n\n', rpm*1000/abs(VD(k)));

%% ---------------- Optional SolidWorks overlay ----------------
haveSW = ~isempty(swDispFile) && isfile(swDispFile);
if haveSW
    [t, Ysw, Fd] = readSW(swDispFile);
    T = 2*pi/abs(w2);                              % crank period, s
    % Velocity / acceleration: SolidWorks export if given, else spectral
    % differentiation of the SolidWorks displacement (whole periods only).
    [Vd, Ad] = spectralDiff(t, Ysw, T, nHarm);
    srcV = 'SolidWorks export'; srcA = srcV;
    onGrid = @(F, v) accumarray(F - Fd(1) + 1, v, size(t), [], NaN);  % align by frame number
    if ~isempty(swVelFile) && isfile(swVelFile), [~, v, Fv] = readSW(swVelFile); Vsw = onGrid(Fv, v);
    else, Vsw = Vd; srcV = 'differentiated SW displacement'; end
    if ~isempty(swAccFile) && isfile(swAccFile), [~, a, Fa] = readSW(swAccFile); Asw = onGrid(Fa, a);
    else, Asw = Ad; srcA = 'differentiated SW displacement'; end

    % Crank angle in the SolidWorks study: th2(t) = th0 + w2*t.
    % th0 is found from the position data alone (least squares, grid search
    % then refinement); velocity/acceleration are then compared with no
    % further fitting. The opposite crank direction is checked as well.
    fitTh0 = @(w) fminsearch(@(p) sum((Ysw - kin(p + w*t)).^2), ...
                  gridTh0(@(p) sum((Ysw - kin(p + w*t)).^2)), ...
                  optimset('TolX',1e-10,'TolFun',1e-12));
    th0  = mod(fitTh0(w2), 2*pi);    th0o = mod(fitTh0(-w2), 2*pi);
    rmsY = @(p,w) sqrt(mean((Ysw - kin(p + w*t)).^2));
    [Ya, Va, Aa] = kin(th0 + w2*t);

    fprintf('=== SolidWorks vs analytical (%d samples, %.3f s = %.2f cycles) ===\n', ...
            numel(t), t(end)-t(1), (t(end)-t(1))/T);
    fprintf('Crank angle at t = 0 in SolidWorks: %.3f deg (assumed %s)\n', ...
            rad2deg(th0), ternary(w2>0,'CCW','CW'));
    fprintf('Position RMS for assumed direction: %.4f mm, opposite direction: %.4f mm\n', ...
            rmsY(th0,w2), rmsY(th0o,-w2));
    fprintf('SW extremes: Ymax = %.2f mm (Smin = %.2f), Ymin = %.2f mm (Smax = %.2f)\n', ...
            max(Ysw), -max(Ysw), min(Ysw), -min(Ysw));
    fprintf('SW stroke L = %.2f mm, penetration P = %.2f mm\n', ...
            max(Ysw)-min(Ysw), -min(Ysw)-Sf);
    fprintf('Velocity source: %s; acceleration source: %s\n', srcV, srcA);
    rep = @(n,x,y,u) fprintf('%-13s max|diff| = %10.4g %s, RMS = %10.4g %s, max|diff|/peak = %.2g %%\n', ...
        n, max(abs(x-y),[],'omitnan'), u, sqrt(mean((x-y).^2,'omitnan')), u, 100*max(abs(x-y),[],'omitnan')/max(abs(y)));
    rep('Position', Ysw, Ya, 'mm');
    rep('Velocity', Vsw, Va, 'mm/s');
    rep('Acceleration', Asw, Aa, 'mm/s^2');
    fprintf('Missing SolidWorks samples: velocity %d, acceleration %d (solver start-up frames)\n', sum(isnan(Vsw)), sum(isnan(Asw)));
    % Same comparison after the first crank revolution (start-up transient excluded)
    k1 = t >= T;
    fprintf('--- after the first revolution (t >= %.2f s) ---\n', T);
    rep('Position', Ysw(k1), Ya(k1), 'mm');  rep('Velocity', Vsw(k1), Va(k1), 'mm/s');  rep('Acceleration', Asw(k1), Aa(k1), 'mm/s^2');
    % Cross-check: derivatives of the SW displacement vs analytical
    fprintf('--- differentiated SW displacement vs analytical (t >= T) ---\n');
    rep('Velocity', Vd(k1), Va(k1), 'mm/s');  rep('Acceleration', Ad(k1), Aa(k1), 'mm/s^2');
    dv = abs(Vsw-Va); dv(~k1) = 0; da = abs(Asw-Aa); da(~k1) = 0;
    [~,iv] = max(dv); [~,ia] = max(da);
    fprintf('Largest v diff (t>=T) at t = %.4f s (th2 = %.1f deg); largest a diff at t = %.4f s (th2 = %.1f deg)\n', t(iv), mod(rad2deg(th0+w2*t(iv)),360), t(ia), mod(rad2deg(th0+w2*t(ia)),360));
    fprintf('First 10 frames, v_SW - v_LC (mm/s): %s\n', mat2str(round(Vsw(1:10)-Va(1:10),2)'));
    fprintf('First 14 frames, a_SW - a_LC (mm/s^2): %s\n', mat2str(round(Asw(1:14)-Aa(1:14),1)'));
    % SolidWorks values at theta2 = 0 (interpolated in time)
    t0 = mod(-th0/w2, T);
    fprintf('SolidWorks at th2 = 0 (t = %.5f s): Y = %.3f mm, v = %+.3f mm/s, a = %+.3f mm/s^2\n', ...
        t0, interp1(t,Ysw,t0,'spline'), interpOK(t,Vsw,t0), interpOK(t,Asw,t0));
    fprintf('Analytical at th2 = 0                 : Y = %.3f mm, v = %+.3f mm/s, a = %+.3f mm/s^2\n\n', ...
        Y0, V0, A0);
    % SolidWorks at every theta2 = 0 crossing in the record (start-up excluded from the mean)
    tk = t0 + (0:floor((t(end)-t0)/T))*T;
    Yk = interp1(t,Ysw,tk,'spline'); Vk = interpOK(t,Vsw,tk); Ak = interpOK(t,Asw,tk);
    for j = 1:numel(tk)
        fprintf('  crossing %d (t = %.5f s): Y = %.4f, v = %+.4f, a = %+.4f\n', j, tk(j), Yk(j), Vk(j), Ak(j));
    end
    fprintf('Mean of crossings 2-%d: Y = %.4f mm, v = %+.4f mm/s, a = %+.4f mm/s^2\n\n', numel(tk), mean(Yk(2:end)), mean(Vk(2:end)), mean(Ak(2:end)));

    % Data table for the report / appendix
    Tab = table(t, mod(rad2deg(th0 + w2*t),360), Ysw, Ya, Ysw-Ya, Vsw, Va, Vsw-Va, Asw, Aa, Asw-Aa, ...
        'VariableNames', {'t_s','theta2_deg','Y_SW_mm','Y_LC_mm','dY_mm', ...
        'v_SW_mm_s','v_LC_mm_s','dv_mm_s','a_SW_mm_s2','a_LC_mm_s2','da_mm_s2'});
    xls = fullfile(here, 'LoopClosure_vs_SolidWorks.xlsx');
    if isfile(xls), delete(xls); end
    writetable(Tab, xls, 'Sheet', 'Comparison');

    % SolidWorks displacement over several cycles with Ss, Sf and extremes
    fig = figure('Color','w','Units','centimeters','Position',[2 2 16 11]);
    try, theme(fig,'light'); catch, end
    plot(t, Ysw, 'k-', 'LineWidth', 1.4); hold on; grid on;
    yline(-Ss,'b--'); yline(-Sf,'b-.');
    iT = find(islocalmax(Ysw)); iB = find(islocalmin(Ysw));
    plot(t(iT), Ysw(iT), 'r^', 'MarkerFaceColor','r', 'MarkerSize', 5);
    plot(t(iB), Ysw(iB), 'rv', 'MarkerFaceColor','r', 'MarkerSize', 5);
    xlabel('Time t (s)'); ylabel('Punch-tip position Y_C (mm)');
    set(gca,'FontName','Times New Roman','FontSize',10);
    ax = gca; ax.YAxis.Exponent = 0; ytickformat('%,.0f');
    ylim([-850 -560]);
    legend({'SolidWorks Motion', sprintf('Top of stock S_s = %g mm', Ss), ...
            sprintf('Bottom of stock S_f = %g mm', Sf), ...
            sprintf('Top extreme (S_{min} = %.2f mm)', -mean(Ysw(iT))), ...
            sprintf('Bottom extreme (S_{max} = %.2f mm)', -mean(Ysw(iB)))}, ...
           'Location','southoutside','NumColumns',2,'FontName','Times New Roman');
    exportgraphics(fig, fullfile(here,'Fig_SW_Position_Cycles.png'), 'Resolution', 300);
    try, print(fig, fullfile(here,'Fig_SW_Position_Cycles'), '-dmeta'); catch, end
end

%% ---------------- Plots (one cycle vs crank angle) ----------------
deg = rad2deg(th2);
names = {'Punch-tip position Y_C (mm)','Punch-tip velocity v_C (mm/s)','Punch-tip acceleration a_C (mm/s^2)'};
files = {'Fig_LoopClosure_Position','Fig_LoopClosure_Velocity','Fig_LoopClosure_Acceleration'};
data  = {Yc, Vc, Ac};
if haveSW, swData = {Ysw, Vsw, Asw}; swDeg = mod(rad2deg(th0 + w2*t), 360); end
for f = 1:3
    fig = figure('Color','w','Units','centimeters','Position',[2 2 16 8]);
    try, theme(fig,'light'); catch, end      % white background for the report
    plot(deg, data{f}, 'k-', 'LineWidth', 1.4); hold on; grid on;
    leg = {'Analytical (loop closure)'};
    if haveSW
        plot(swDeg(1:3:end), swData{f}(1:3:end), 'ro', 'MarkerSize', 3);
        leg{end+1} = 'SolidWorks Motion';
    end
    if f == 1
        yline(-Ss,'b--'); yline(-Sf,'b-.'); leg = [leg {'Top of stock S_s','Bottom of stock S_f'}];
    end
    xline(0,'k:','HandleVisibility','off');
    xlim([0 360]); xticks(0:45:360);
    xlabel('Crank angle \theta_2 (deg)'); ylabel(names{f});
    set(gca,'FontName','Times New Roman','FontSize',10);
    ax = gca; ax.YAxis.Exponent = 0;             % full numbers, no x10^4
    ytickformat('%,.0f');
    legend(leg,'Location','best','FontName','Times New Roman');
    exportgraphics(fig, fullfile(here,[files{f} '.png']), 'Resolution', 300);
    try, print(fig, fullfile(here,files{f}), '-dmeta'); catch, end   % .emf for Word (Windows)
end

%% ---------------- Local function ----------------
function [Yc, Vc, Ac, th3, w3, a3] = loopClosure(th2, r1, r2, r3, BC, w2, a2)
    % Position: x-equation gives cos(th3); assembly branch with B below O
    c3  = (r1 - r2*cos(th2))/r3;
    th3 = -acos(c3);                       % sin(th3) < 0
    yB  = r2*sin(th2) + r3*sin(th3);
    % Velocity
    w3  = -r2*w2*sin(th2) ./ (r3*sin(th3));
    vB  =  r2*w2*cos(th2) + r3*w3.*cos(th3);
    % Acceleration
    a3  = -(r2*a2*sin(th2) + r2*w2^2*cos(th2) + r3*w3.^2.*cos(th3)) ./ (r3*sin(th3));
    aB  =  r2*a2*cos(th2) - r2*w2^2*sin(th2) + r3*a3.*cos(th3) - r3*w3.^2.*sin(th3);
    % Punch tip
    Yc = yB - BC;  Vc = vB;  Ac = aB;
end

function v = interpOK(t, y, t0)
    ok = ~isnan(y);  v = interp1(t(ok), y(ok), t0, 'spline');
end

function [t, y, F] = readSW(file)
    % Reads a SolidWorks Motion plot export: rows "Frame,Time,Value,...".
    % Time is rebuilt from the frame number because SolidWorks rounds it
    % to 1 ms in the export (frames are equally spaced).
    L = readlines(file); F = []; tr = []; y = [];
    for k = 1:numel(L)
        c = split(L(k), ',');
        if numel(c) >= 3
            v = str2double(c(1:3));
            if all(~isnan(v)), F(end+1,1) = v(1); tr(end+1,1) = v(2); y(end+1,1) = v(3); end %#ok<AGROW>
        end
    end
    dt = (tr(end) - tr(1))/(F(end) - F(1));
    t  = tr(1) + (F - F(1))*dt;
end

function [v, a] = spectralDiff(t, y, T, nHarm)
    % First and second time derivatives of a T-periodic sampled signal,
    % keeping harmonics up to nHarm of the fundamental 1/T.
    dt = t(2) - t(1);
    nP = floor((t(end) - t(1) + dt/2)/T);           % whole periods available
    N  = round(nP*T/dt);                            % samples in those periods
    Y  = fft(y(1:N));
    k  = [0:ceil(N/2)-1, -floor(N/2):-1]';          % FFT bin index
    w  = 2*pi*k/(N*dt);                             % rad/s
    keep = abs(k) <= nHarm*nP;
    vN = real(ifft(Y.*(1i*w).*keep));
    aN = real(ifft(Y.*(-(w.^2)).*keep));
    idx = mod((0:numel(t)-1)', N) + 1;              % extend periodically
    v = vN(idx);  a = aN(idx);
end

function p = gridTh0(errFun)
    g = linspace(0, 2*pi, 3601);
    e = arrayfun(errFun, g);
    [~, j] = min(e);  p = g(j);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
