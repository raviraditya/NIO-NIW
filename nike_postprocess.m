% Gets the numbers for Tables 2, 3 and S2 from the mat files
% run nike_main_analysis.m before this
% (sea level rows of Table S2 come from nike_sla_environment.m)

clc; clear; close all;

DATA_DIR = 'results';
STORM    = {'KYARR','AMPHAN','FANI','TAUKTAE'};

% these three are extra files, rows that need them are NaN if they are not there
Rm = try_load(DATA_DIR,'RMAX_WDR.mat');  Ro = try_load(DATA_DIR,'ROTARY_CELLS.mat');
N = {};  X = [];
for s = 1:4
    S = load(find_file(DATA_DIR,[STORM{s} '_V21.mat']));  V = try_load(DATA_DIR,[STORM{s} '_vertprop.mat']);
    z = S.z(:);  nt = numel(S.MLD_m);  r = {};
    Ec = S.NIKE_coherent_z_save;  Eb = S.NIKE_band_z_save;  Ew = S.NIKE_broadband_z_save;  ml = S.MLD_m(:);
    c = nan(nt,3);  d = c;   % whole column (c) and below the mixed layer (d): fit, band, windowed
    for i = 1:nt
        if ~isfinite(ml(i)), continue; end
        c(i,:) = [layer(z,Ec(i,:),0,700) layer(z,Eb(i,:),0,700) layer(z,Ew(i,:),0,700)];
        d(i,:) = [layer(z,Ec(i,:),ml(i),700) layer(z,Eb(i,:),ml(i),700) NaN];
    end
    k = c(:,1) > 0;  kb = c(:,2) > 0;

    % table 2
    p1 = S.WindPower_NI_Wm2(:);  p2 = S.WindPower_NIband_Wm2(:);
    w = [last(S.WindWork_signed_Jm2) last(S.WindWork_band_signed_Jm2) last(S.WindWork_pos_Jm2) last(S.WindWork_band_pos_Jm2)]/1e3;
    pk = [max(S.NIKE_coherent_Jm2) max(S.NIKE_band_Jm2) max(S.NIKE_broadband_Jm2)]/1e3;
    a = fin(S.phase_tau_uI_deg);  b = fin(S.phase_tau_uIband_deg);
    r = add(r,'Mean wind stress (N m-2)',mn(S.WindStress_Nm2));
    r = add(r,'Mean tau.uI, fit (W m-2)',mn(p1));                    r = add(r,'Mean tau.uI, band (W m-2)',mn(p2));
    r = add(r,'Wind work signed, fit (kJ m-2)',w(1));                r = add(r,'Wind work signed, band (kJ m-2)',w(2));
    r = add(r,'Wind work positive only, fit (kJ m-2)',w(3));         r = add(r,'Wind work positive only, band (kJ m-2)',w(4));
    r = add(r,'Retention, fit (%)',100*w(1)/w(3));                   r = add(r,'Retention, band (%)',100*w(2)/w(4));
    r = add(r,'Median phase, fit (deg)',median(a));                  r = add(r,'Median phase, band (deg)',median(b));
    r = add(r,'Within 45 deg, fit (%)',100*mean(abs(a) < 45));       r = add(r,'Within 45 deg, band (%)',100*mean(abs(b) < 45));
    v = NaN;  if ~isempty(Rm), v = median(fin(Rm.OUT.(STORM{s}).S)); end
    r = add(r,'Median S',v);
    r = add(r,'Peak NIKE, fit (kJ m-2)',pk(1));  r = add(r,'Peak NIKE, band (kJ m-2)',pk(2));  r = add(r,'Peak windowed KE (kJ m-2)',pk(3));
    r = add(r,'Near-inertial share of windowed KE',share(S));
    r = add(r,'Mean coherent fraction',mn(S.Coherence_Ratio));
    r = add(r,'Fit / band-passed energy',mn(S.NIKE_cohx_Jm2)/mn(S.NIKE_band_Jm2));
    r = add(r,'Mean surface uI, fit (m s-1)',mn(S.uI_amp_surf));     r = add(r,'Mean surface uI, band (m s-1)',mn(S.uIband_amp_surf));
    r = add(r,'Below mixed layer, fit (%)',100*mn(d(k,1)./c(k,1)));  r = add(r,'Below mixed layer, band (%)',100*mn(d(kb,2)./c(kb,2)));
    r = add(r,'Penetration ratio P',mn(d(k,1)./c(k,3)));
    p = tmean(Ec);  r = add(r,'Below 200 m, fit (%)',100*layer(z,p,200,700)/layer(z,p,0,700));
    p = tmean(Eb);  r = add(r,'Below 200 m, band (%)',100*layer(z,p,200,700)/layer(z,p,0,700));
    v = NaN;  if ~isempty(V), v = 2*pi/abs(median(fin(V.mslopes))); end
    r = add(r,'Vertical wavelength (m), not used for Tauktae',v);
    r = add(r,'Peak NIKE / signed wind work, fit',pk(1)/w(1));       r = add(r,'Peak NIKE / signed wind work, band',pk(2)/w(2));

    % table 3
    m = fin(ml);  m0 = median(m(1:5));  bl = fin(S.BLT_m);  ri = fin(S.Ri_min_100m);  ar = fin(S.Asymmetry_Ratio);
    r = add(r,'Mean mixed layer (m)',mean(m));  r = add(r,'Pre-storm mixed layer (m)',m0);
    r = add(r,'Maximum mixed layer, steps with energy (m)',max(ml(c(:,1) > 0.01*max(c(:,1)))));
    r = add(r,'Mean barrier layer (m)',mean(bl));                    r = add(r,'Barrier layer > 5 m (%)',100*mean(bl > 5));
    r = add(r,'Median 5th-percentile Ri',median(ri));                r = add(r,'Ri < 0.25 (%)',100*mean(ri < 0.25));
    f0 = NaN;  q0 = NaN;  f2 = NaN;  q2 = NaN;
    if ~isempty(Ro), [f0,q0] = rotary(Ro,STORM{s},0);  [f2,q2] = rotary(Ro,STORM{s},200); end
    r = add(r,'Clockwise peak at the surface (f)',f0);  r = add(r,'Rotary coefficient, surface',q0);  r = add(r,'Rotary coefficient, 200 m',q2);
    r = add(r,'Median right/left ratio',median(ar));                 r = add(r,'Right-biased (%)',100*mean(ar >= 1.5));
    r = add(r,'Ratio of the mean stresses, right/left',mn(S.WindStress_right_Nm2)/mn(S.WindStress_left_Nm2));
    r = add(r,'Right/left ratio of the mean column energies',mn(S.NIKE_coherent_right_Jm2)/mn(S.NIKE_coherent_left_Jm2));
    r = add(r,'Mean |vorticity|/f',mn(abs(S.zeta_save(:))./abs(S.f_tc(:))));  r = add(r,'Mean strain rate (1e-6 s-1)',1e6*mn(S.strain_rate));

    % table S2
    r = add(r,'Peak wind stress (N m-2)',max(S.WindStress_Nm2));     r = add(r,'Timesteps with negative power',sum(p1 < 0));
    r = add(r,'  out of',sum(isfinite(p1)));
    r = add(r,'Mean NIKE above the mixed layer, fit (kJ m-2)',mn(c(k,1)-d(k,1))/1e3);   r = add(r,'  band',mn(c(kb,2)-d(kb,2))/1e3);
    r = add(r,'Mean NIKE below the mixed layer, fit (kJ m-2)',mn(d(k,1))/1e3);          r = add(r,'  band',mn(d(kb,2))/1e3);
    r = add(r,'Mean centroid depth (m)',mn(S.NIKE_centroid_m(k)));   r = add(r,'Mean isothermal layer (m)',mn(S.ILD_m));
    r = add(r,'Mean Langmuir number',mn(S.La_t));                    r = add(r,'Clockwise peak at 200 m (f)',f2);
    r = add(r,'Left-biased (%)',100*mean(ar <= 0.67));               r = add(r,'Mean effective f / f',mn(S.f_eff(:)./S.f_tc(:)));
    r = add(r,'Mean SST (C)',mn(S.SST_C));                           r = add(r,'Mean heat content (kJ cm-2)',mn(S.OHC_Jm2)/1e7);
    r = add(r,'Median horizontal wavelength (km)',median(fin(S.lam_h_km)));
    N = r(:,1);  X(:,s) = cell2mat(r(:,2));
end

fid = fopen(fullfile(DATA_DIR,'TABLE_VALUES.txt'),'w');
for f = [1 fid]
    fprintf(f,'\n%-48s%10s%10s%10s%10s\n','',STORM{:});
    for i = 1:numel(N), fprintf(f,'%-48s%10.4g%10.4g%10.4g%10.4g\n',N{i},X(i,:)); end
end
fclose(fid);

%% functions
function r = add(r,name,v), r(end+1,:) = {name,v}; end
function x = fin(x),  x = double(x(isfinite(x)));  x = x(:); end
function m = mn(x),   x = x(isfinite(x));  m = sum(double(x))/numel(x); end
function v = last(x), x = x(isfinite(x));  v = x(end); end
function p = tmean(E), p = nan(1,size(E,2));  for i = 1:numel(p), p(i) = mn(E(:,i)); end, end

function s = layer(z,p,a,b)
% integral of the profile from depth a to depth b
    p = p(:);  g = isfinite(p);  s = NaN;  if sum(g) < 2, return; end
    z = z(g);  p = p(g);  b = min(b,z(end));  s = 0;  if b <= a, return; end
    x = [a; z(z > a & z < b); b];  s = trapz(x,interp1(z,p,x));
end

function v = share(S)
% near-inertial part of the surface current variance, median over 96 h windows
    i0 = ceil(size(S.u_surf_save,2)/2);  U = [S.u_surf_save(:,i0) S.v_surf_save(:,i0)];  g = all(isfinite(U),2);  n = size(U,1);  t = (1:n).';
    q = min(max(t,find(g,1)),find(g,1,'last'));
    U = interp1(t(g),U(g,:),q);  fc = abs(mn(S.f_tc))*86400/(2*pi);
    [b,a] = butter(2,S.BAND(:).'*fc/4,'bandpass');  B = filtfilt(b,a,detrend(U));  r = nan(n,1);
    for i = 17:n-16
        w = i-16:i+16;  if sum(g(w)) < 0.75*33, continue; end
        x = detrend(U(w,:));  r(i) = sum(sum(B(w,:).^2))/sum(sum(x.^2));
    end
    v = median(r(isfinite(r)));
end

function [f,q] = rotary(R,name,lev)
% clockwise peak and rotary coefficient (0.7f to 1.5f) after the storm
    nu = double(R.NU(:));  A = R.R.(name);  k = find(double(R.LEVELS(:)) == lev);
    c = col(A.CWA,k,numel(nu));  e = col(A.CCA,k,numel(nu));
    w = find(nu >= 0.5 & nu <= 2);  [~,i] = max(c(w));  f = nu(w(i));
    w = nu >= 0.7-1e-9 & nu <= 1.5+1e-9;  a = trapz(nu(w),c(w));  b = trapz(nu(w),e(w));  q = (a-b)/(a+b);
end

function x = col(A,k,n), A = double(A);  if size(A,1) ~= n, A = A.'; end, x = A(:,k); end

function S = try_load(d,name)
    S = [];
    try, S = load(find_file(d,name)); catch, fprintf('%s not found, its rows will be NaN\n',name); end
end

function f = find_file(d,name)
    f = fullfile(d,name);  if exist(f,'file'), return; end
    h = dir(fullfile(d,'**',name));  if isempty(h), error('cannot find %s in %s',name,d); end
    f = fullfile(h(1).folder,h(1).name);
end
