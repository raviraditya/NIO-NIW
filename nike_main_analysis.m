% Main analysis for the four cyclones (Kyarr, Amphan, Fani, Tauktae)
% Run this one first, the other scripts use its output.
%
% data: HYCOM u,v,T,S (3-hourly), ERA5 stress, track csv files, SST, OHC, Stokes drift
%        GSW toolbox, and the signal processing, statistics and mapping toolboxes
% output: one STORMname.mat per cyclone in the results folder
%
%   1. picks the points: track positions + fixed stations (5 on the track, 1 right, 1 left)
%   2. T and S in a +/-2 deg box -> mixed layer (0.03 kg/m3 from 10 m), ILD, barrier layer, N2
%   3. near-inertial current at every cell: fit at f in a 96 h window, and bandpass 0.7f-1.5f,
%      then energy averaged over the 150 km disk
%   4. removes the energy that was there before the storm (mixed layer only)
%   5. wind stress, wind work, phase, vorticity, strain, Ri, Langmuir number
%
% note: "broadband" in the variable names is the total windowed kinetic energy in the paper
% note: track results move with the storm, station results do not
clc; clear; close all;

DATA = 'data';   % folder with the input files
OUT  = 'results';     % the mat files go here

STORM_LIST    = {'KYARR','AMPHAN','FANI','TAUKTAE'};
WIN_HR        = 48;
BASELINE_DAYS = 5;
PAD_DAYS      = 14;   % extra days on both sides so the filter has room
WAKE_DAYS     = 10;   % length of the fixed station records
MIN_WAKE_DAYS = 5;   % skip a station if it has less than this
N_TOP_STN     = 5;   % stations on the track
OFFSET_KM     = 100;   % km, right and left stations
BAND          = [0.70 1.50]; % x f
BAND_ORDER    = 2;   % butter doubles this for a bandpass, so it is really 4
R_NI          = 150;   % km, radius of the disk
DEPTH_CHUNK   = 8;

if isempty(which('gsw_sigma0')), error('add the GSW toolbox to the matlab path first'); end
if ~exist(OUT,'dir'), mkdir(OUT); end

for iSTORM = 1:numel(STORM_LIST)

STORM_ID = STORM_LIST{iSTORM};
cfg = get_storm_config(STORM_ID,DATA);

fprintf('\n----- %s -----\n', cfg.name);
fprintf(' window +/-%d h | band %.2f-%.2ff, filter order %d | R_NI %d km\n', ...
    WIN_HR, BAND(1), BAND(2), 2*BAND_ORDER, R_NI);

g = 9.81;  Omega = 7.2921e-5;  rho0 = 1025;
DELTA_RHO = 0.03;  DELTA_T = 0.2;  Hmax = 700;
twin_hours = -WIN_HR:3:WIN_HR;
nw   = numel(twin_hours);

%% track
Ttrk    = readtable(cfg.track_path);
time_tc = datetime(Ttrk.year,Ttrk.month,Ttrk.day,Ttrk.hour,0,0);
lat_tc  = Ttrk.lat;  lon_tc = Ttrk.lon;
nt      = numel(time_tc);
heading_rad = compute_heading(lat_tc, lon_tc, cfg.heading_smooth_window);

%% grid, time axis
uv_files = dir(fullfile(cfg.uv_path,'*.nc'));
ts_files = dir(fullfile(cfg.ts_path,'*.nc'));
if isempty(uv_files), error('No UV3Z files in %s', cfg.uv_path); end
if isempty(ts_files), error('No TS3Z files in %s', cfg.ts_path); end

fn0   = fullfile(uv_files(1).folder, uv_files(1).name);
lon_g = ncread(fn0,'lon');  lat_g = ncread(fn0,'lat');
depth = ncread(fn0,'depth');
idz   = find(depth <= Hmax);
z     = depth(idz);  z = z(:);
nz    = numel(z);

[uv_times, uv_fidx, uv_tidx] = index_time_axis(uv_files);
[ts_times, ts_fidx, ts_tidx] = index_time_axis(ts_files);

t_full = (time_tc(1)-days(PAD_DAYS)) : hours(3) : (time_tc(end)+days(PAD_DAYS));
t_full = t_full(:);
% keep only the times we have files for, otherwise the filter sees made up values at the ends
t_full = t_full(t_full >= min(uv_times)-hours(1.6) & ...
                t_full <= max(uv_times)+hours(1.6));
nf = numel(t_full);
if t_full(1) > time_tc(1)-days(BASELINE_DAYS)-hours(WIN_HR)
    warning('record starts %s; the pre-storm baseline window may be incomplete', ...
        datestr(t_full(1)));
end

f_mean = abs(mean(2*Omega*sind(lat_tc),'omitnan'));
f_cpd  = f_mean*86400/(2*pi);
Ti_hr  = 24/f_cpd;
fprintf(' f_mean = %.4e 1/s | Ti = %.1f h | record = %.0f h (%.1f Ti)\n', ...
    f_mean, Ti_hr, hours(t_full(end)-t_full(1)), hours(t_full(end)-t_full(1))/Ti_hr);

%% evaluation points
% 1        = before the storm, at the first track position (baseline)
% 2..nt+1  = track points, these move with the storm so every step is a different water column
% nt+2..np = fixed stations, same water column all the time

% stress at each track point, only needed here to pick the stations
t_e0 = nc_time(cfg.stress_file);
tx0  = ncread(cfg.stress_file,'iews');
ty0  = ncread(cfg.stress_file,'inss');
try
    lo0 = ncread(cfg.stress_file,'lon');  la0 = ncread(cfg.stress_file,'lat');
catch
    lo0 = ncread(cfg.stress_file,'longitude'); la0 = ncread(cfg.stress_file,'latitude');
end
[LonE0,LatE0] = meshgrid(lo0, la0);
tau_tc = nan(nt,1);
for it = 1:nt
    [de,ie] = min(abs(t_e0 - time_tc(it)));
    if de > hours(1.5), continue; end
    a = interp2(LonE0,LatE0,tx0(:,:,ie).',lon_tc(it),lat_tc(it));
    b = interp2(LonE0,LatE0,ty0(:,:,ie).',lon_tc(it),lat_tc(it));
    tau_tc(it) = hypot(a,b);
end
clear tx0 ty0 LonE0 LatE0

dt_trk   = median(diff(time_tc));
t_latest = t_full(end) - hours(WIN_HR);     % last time with a full window

% go through the track points from strongest stress down
[~,ord] = sort(tau_tc,'descend','MissingPlacement','last');
cand = [];  n_rej_land = 0;  n_rej_short = 0;
for q = 1:numel(ord)
    if numel(cand) >= N_TOP_STN, break; end
    c = ord(q);
    if ~isfinite(tau_tc(c)), break; end
    if time_tc(c) + days(MIN_WAKE_DAYS) > t_latest
        n_rej_short = n_rej_short + 1;  continue
    end
    if ~station_is_deep(lon_tc(c), lat_tc(c), time_tc(c), lon_g, lat_g, ...
                        idz, nz, z, ts_files, ts_times, ts_fidx, ts_tidx)
        n_rej_land = n_rej_land + 1;  continue
    end
    cand(end+1,1) = c;
end

st_lat_l = [];  st_lon_l = [];  st_time_l = datetime.empty(0,1);
st_h_l   = [];  st_i_l   = [];  st_kind   = {};
for k = 1:numel(cand)
    c = cand(k);
    st_lat_l(end+1,1)  = lat_tc(c);
    st_lon_l(end+1,1)  = lon_tc(c);
    st_time_l(end+1,1) = time_tc(c);
    st_h_l(end+1,1)    = heading_rad(c);
    st_i_l(end+1,1)    = c;
    st_kind{end+1,1}   = sprintf('track%d', k);
end

% two more stations, right and left of station 1
% right of the track is +(sin h, -cos h), same sign as used for the disk halves
if ~isempty(cand) && OFFSET_KM > 0
    c = cand(1);  h = heading_rad(c);
    for sgn = [1 -1]
        dxk =  sgn * OFFSET_KM * sin(h);
        dyk = -sgn * OFFSET_KM * cos(h);
        la2 = lat_tc(c) + dyk/111;
        lo2 = lon_tc(c) + dxk/(111*cosd(lat_tc(c)));
        if sgn > 0, knd = 'right'; else, knd = 'left'; end
        if ~station_is_deep(lo2, la2, time_tc(c), lon_g, lat_g, ...
                            idz, nz, z, ts_files, ts_times, ts_fidx, ts_tidx)
            fprintf(' %s offset station at %.2f N %.2f E is land or shelf, dropped\n', ...
                knd, la2, lo2);
            continue
        end
        st_lat_l(end+1,1)  = la2;
        st_lon_l(end+1,1)  = lo2;
        st_time_l(end+1,1) = time_tc(c);
        st_h_l(end+1,1)    = h;
        st_i_l(end+1,1)    = c;
        st_kind{end+1,1}   = knd;
    end
end

nstn = numel(st_lat_l);
if nstn == 0
    warning(['no track point qualifies as a deep-water station ' ...
             '(%d rejected as land or shelf, %d for too little archive); ' ...
             'the station block will be empty'], n_rej_land, n_rej_short);
end

ep_lat  = [lat_tc(1); lat_tc];
ep_lon  = [lon_tc(1); lon_tc];
ep_t    = [time_tc(1)-days(BASELINE_DAYS); time_tc];
ep_h    = [heading_rad(1); heading_rad];
st_slot = cell(nstn,1);
for k = 1:nstn
    tw = (st_time_l(k) : dt_trk : ...
          min(st_time_l(k)+days(WAKE_DAYS), t_latest)).';
    st_slot{k} = numel(ep_lat) + (1:numel(tw)).';
    ep_lat = [ep_lat; repmat(st_lat_l(k), numel(tw), 1)];
    ep_lon = [ep_lon; repmat(st_lon_l(k), numel(tw), 1)];
    ep_t   = [ep_t;   tw];
    ep_h   = [ep_h;   repmat(st_h_l(k),  numel(tw), 1)];
end
np      = numel(ep_lat);
is_wake = [false; false(nt,1); true(np-nt-1,1)];

% station 1 also gets its own names (st_*, *_wake), the figures use them
if nstn > 0
    st_lat  = st_lat_l(1);   st_lon = st_lon_l(1);
    st_time = st_time_l(1);  st_i   = st_i_l(1);  st_h = st_h_l(1);
    t_wake  = ep_t(st_slot{1});  nwake = numel(t_wake);
else
    st_lat = NaN;  st_lon = NaN;  st_time = NaT;  st_i = NaN;
    st_h   = heading_rad(end);
    t_wake = datetime.empty(0,1);  nwake = 0;
end

fprintf(' evaluation points: 1 baseline + %d track + %d station = %d\n', ...
    nt, np-nt-1, np);
for k = 1:nstn
    s = st_slot{k};
    fprintf('  station %d  %-7s  %6.2f N %7.2f E  tau %.3f  %s to %s (%.1f d)\n', ...
        k, st_kind{k}, st_lat_l(k), st_lon_l(k), tau_tc(st_i_l(k)), ...
        datestr(ep_t(s(1)),'dd-mmm HH:MM'), datestr(ep_t(s(end)),'dd-mmm HH:MM'), ...
        days(ep_t(s(end))-ep_t(s(1))));
end
if n_rej_land > 0 || n_rej_short > 0
    fprintf(' rejected %d candidate(s): %d land or shelf, %d short archive\n', ...
        n_rej_land+n_rej_short, n_rej_land, n_rej_short);
end

%% box and union mask
% box big enough for all disks, stations too
ix = find(lon_g >= min(ep_lon)-2.2 & lon_g <= max(ep_lon)+2.2);
iy = find(lat_g >= min(ep_lat)-2.2 & lat_g <= max(ep_lat)+2.2);
nx = numel(ix);  ny = numel(iy);  ncell = ny*nx;
[LonSub,LatSub] = meshgrid(lon_g(ix), lat_g(iy));

MKfull = false(ncell, np);
MKR    = false(ncell, np);
MKL    = false(ncell, np);
WIN    = false(nf, np);
for ip = 1:np
    d = distdim(distance(ep_lat(ip),ep_lon(ip),LatSub,LonSub),'deg','km');
    m = d <= R_NI;
    dy = (LatSub-ep_lat(ip))*111;
    dx = (LonSub-ep_lon(ip))*111*cosd(ep_lat(ip));
    cz = dx*sin(ep_h(ip)) - dy*cos(ep_h(ip));
    MKfull(:,ip) = m(:);
    MKR(:,ip)    = m(:) & cz(:) >= 0;
    MKL(:,ip)    = m(:) & cz(:) <  0;
    WIN(:,ip)    = abs(hours(t_full - ep_t(ip))) <= WIN_HR + 1e-6;
end

uni   = find(any(MKfull,2));   % cells that are inside a disk at some time
nuni  = numel(uni);
MK    = MKfull(uni,:);
MKRu  = MKR(uni,:);
MKLu  = MKL(uni,:);
LonU  = LonSub(uni);  LatU = LatSub(uni);
fprintf(' box %d x %d = %d cells | union corridor %d cells (%.0f%%)\n', ...
    nx, ny, ncell, nuni, 100*nuni/ncell);

% which file and which record for every time
ff = nan(nf,1); tt_i = nan(nf,1);
for jf = 1:nf
    [a,b] = find_time(uv_times, uv_fidx, uv_tidx, t_full(jf));
    if ~isempty(a), ff(jf) = a; tt_i(jf) = b; end
end
fprintf(' matched %d/%d velocity slots\n', sum(isfinite(ff)), nf);

cidx_t = nan(np,1);
for ip = 1:np
    [dmin,k] = min(abs(t_full - ep_t(ip)));
    if dmin <= hours(1.6), cidx_t(ip) = k; end
end

%% pass 1, temperature and salinity
fprintf('\n PASS 1, thermodynamics, %d points\n', np);
MLD_ep = nan(np,1); ILD_ep = nan(np,1); BLT_ep = nan(np,1);
rho_ep = nan(np,nz); N2_ep = nan(np,nz-1); MLB_ep = nan(np,1);

for ip = 1:np
    jx = find(lon_g >= ep_lon(ip)-2 & lon_g <= ep_lon(ip)+2);
    jy = find(lat_g >= ep_lat(ip)-2 & lat_g <= ep_lat(ip)+2);
    if isempty(jx)||isempty(jy), continue; end
    [fi,ti] = find_time(ts_times, ts_fidx, ts_tidx, ep_t(ip));
    if isempty(fi), continue; end
    fnT = fullfile(ts_files(fi).folder, ts_files(fi).name);
    try
        tb = ncread(fnT,'water_temp',[jx(1) jy(1) idz(1) ti],[numel(jx) numel(jy) nz 1]);
        sb = ncread(fnT,'salinity'  ,[jx(1) jy(1) idz(1) ti],[numel(jx) numel(jy) nz 1]);
    catch, continue; end
    T_p = squeeze(mean(tb,[1 2],'omitnan'));
    S_p = squeeze(mean(sb,[1 2],'omitnan'));
    if size(T_p,1)==1, T_p = T_p.'; S_p = S_p.'; end
    P  = gsw_p_from_z(-z, ep_lat(ip));
    SA = gsw_SA_from_SP(S_p,P,ep_lon(ip),ep_lat(ip));
    CT = gsw_CT_from_pt(SA,T_p);
    rho = gsw_rho(SA,CT,P);
    rho_ep(ip,:) = rho;
    if sum(isfinite(rho)) < 8, continue; end
    [N2,~] = gsw_Nsquared(SA,CT,P,ep_lat(ip));
    N2_ep(ip,:) = max(N2.',1e-9);
    sig0 = gsw_sigma0(SA,CT);   % potential density, use this for the MLD and not in-situ
    MLD_ep(ip) = mld_density(z, sig0, DELTA_RHO);
    ILD_ep(ip) = mld_temperature(z, T_p, DELTA_T);
    BLT_ep(ip) = ILD_ep(ip) - MLD_ep(ip);
    [~,imb] = min(abs(z - MLD_ep(ip)));
    MLB_ep(ip) = g*(sig0(imb)-sig0(1))/rho0;
end

% track points
MLD_m = MLD_ep(2:nt+1);  ILD_m = ILD_ep(2:nt+1);  BLT_m = BLT_ep(2:nt+1);
rho_save = rho_ep(2:nt+1,:);  N2_save = N2_ep(2:nt+1,:);
ML_Buoyancy = MLB_ep(2:nt+1);
fprintf('   valid MLD: %d/%d track, %d/%d station (all %d stations)\n', ...
    sum(isfinite(MLD_m)), nt, sum(isfinite(MLD_ep(nt+2:end))), np-nt-1, nstn);
for k = 1:nstn
    s = st_slot{k};
    fprintf('     station %d %-7s valid MLD %d/%d\n', ...
        k, st_kind{k}, sum(isfinite(MLD_ep(s))), numel(s));
end
if nwake > 0 && sum(isfinite(MLD_ep(st_slot{1}))) == 0
    warning(['the station has no valid MLD at any time. It is on land or ' ...
             'dry in HYCOM. Check st_lat/st_lon before using the block.']);
end

% in-situ density profile for the energy, mean over the track
rho_k = mean(rho_save,1,'omitnan').';
rho_k(~isfinite(rho_k)) = rho0;

%% pass 2, velocity
fprintf('\n PASS 2, velocity, band-pass, energy\n');

Ecoh_z = nan(np,nz); Eband_z = nan(np,nz); Ebrd_z = nan(np,nz);
% Ecohx = fit at f but on the same cells as the band-passed one, needed for their ratio
Ecohx_z = nan(np,nz);
Ecoh_R = nan(np,nz); Ecoh_L  = nan(np,nz);
Eband_R= nan(np,nz); Eband_L = nan(np,nz);
Ebrd_R = nan(np,nz); Ebrd_L  = nan(np,nz);
ncells_used = nan(np,nz);

u0p_save = nan(nt,nz); v0p_save = nan(nt,nz);
u_surf_save = nan(nt,nw); v_surf_save = nan(nt,nw);
uIc = nan(nt,nuni); vIc = nan(nt,nuni);
uBc = nan(nt,nuni); vBc = nan(nt,nuni);
U0full = nan(ncell,nt,'single'); V0full = nan(ncell,nt,'single');
ph_surface = nan(nuni,np);

Fs = 8; fnyq = Fs/2;
w1 = BAND(1)*f_cpd/fnyq;  w2 = BAND(2)*f_cpd/fnyq;
if w1 <= 0 || w2 >= 1 || w1 >= w2
    error('band edges %.3f-%.3f are not realisable at Fs = %g cpd', w1, w2, Fs);
end
[bb,aa] = butter(BAND_ORDER,[w1 w2],'bandpass');   % bandpass
if 3*(max(numel(aa),numel(bb))-1) >= nf
    error('record too short (%d steps) to filter at this band', nf);
end
fprintf('   band %.3f-%.3f cpd, normalised %.4f-%.4f, filter order %d\n', ...
    BAND(1)*f_cpd, BAND(2)*f_cpd, w1, w2, 2*BAND_ORDER);

for k0 = 1:DEPTH_CHUNK:nz
    k1 = min(k0+DEPTH_CHUNK-1,nz);  nzc = k1-k0+1;
    fprintf('   depths %2d-%2d of %d ... ', k0, k1, nz);

    Uc = nan(nuni, nzc, nf, 'single');
    Vc = nan(nuni, nzc, nf, 'single');
    for jf = 1:nf
        if ~isfinite(ff(jf)), continue; end
        fn = fullfile(uv_files(ff(jf)).folder, uv_files(ff(jf)).name);
        try
            ub = ncread(fn,'water_u',[ix(1) iy(1) idz(k0) tt_i(jf)],[nx ny nzc 1]);
            vb = ncread(fn,'water_v',[ix(1) iy(1) idz(k0) tt_i(jf)],[nx ny nzc 1]);
        catch, continue; end
        ua = reshape(permute(ub,[2 1 3]), ncell, nzc);
        va = reshape(permute(vb,[2 1 3]), ncell, nzc);
        Uc(:,:,jf) = single(ua(uni,:));
        Vc(:,:,jf) = single(va(uni,:));
        if k0 == 1
            % track points only
            jp = find(cidx_t == jf & (1:np).' > 1 & (1:np).' <= nt+1);
            for q = 1:numel(jp)
                U0full(:,jp(q)-1) = single(ua(:,1));
                V0full(:,jp(q)-1) = single(va(:,1));
            end
        end
    end

    for kk = 1:nzc
        k = k0+kk-1;
        Ur = double(squeeze(Uc(:,kk,:)));
        Vr = double(squeeze(Vc(:,kk,:)));
        rk = rho_k(k);

        filt_ok = sum(isfinite(Ur),2) >= 0.75*nf & sum(isfinite(Vr),2) >= 0.75*nf;
        P_band = [];  fo = find(filt_ok);
        Ub = [];  Vb = [];
        if any(filt_ok)
            Uw = Ur(filt_ok,:).';  Vw = Vr(filt_ok,:).';
            Uw = fillmissing(Uw,'linear',1,'EndValues','nearest');
            Vw = fillmissing(Vw,'linear',1,'EndValues','nearest');
            Uw = detrend(Uw,1);   Vw = detrend(Vw,1);
            Ub = filtfilt(bb,aa,Uw);   Vb = filtfilt(bb,aa,Vw);
            P_band = Ub.^2 + Vb.^2;
        end

        for ip = 1:np
            wsel = WIN(:,ip);
            if sum(wsel) < 11, continue; end

            Uwin = Ur(:,wsel);  Vwin = Vr(:,wsel);
            gt = ~all(~isfinite(Uwin),1) & ~all(~isfinite(Vwin),1);
            if sum(gt) < 11, continue; end
            Uwin = Uwin(:,gt);  Vwin = Vwin(:,gt);

            ok = MK(:,ip) & all(isfinite(Uwin),2) & all(isfinite(Vwin),2);
            if ~any(ok), continue; end
            ncells_used(ip,k) = sum(ok);

            fr = 2*Omega*sind(ep_lat(ip));
            fv = sign(fr)*max(abs(fr),1e-5);  if fr == 0, fv = 1e-5; end
            tw = t_full(wsel);
            ts = seconds(tw(gt) - ep_t(ip));  ts = ts(:);
            X  = [cos(fv*ts) sin(fv*ts)];

            Ua = detrend_cols(Uwin(ok,:).');
            Va = detrend_cols(Vwin(ok,:).');
            CU = X\Ua;  CV = X\Va;
            Au = hypot(CU(1,:),CU(2,:));  Av = hypot(CV(1,:),CV(2,:));
            ec = 0.25*rk*(Au.^2+Av.^2);
            eb = 0.5 *rk*mean(Ua.^2+Va.^2,1);

            oi = find(ok);
            [~,lr] = ismember(oi, find(MKRu(:,ip)));  isR = lr > 0;
            [~,ll] = ismember(oi, find(MKLu(:,ip)));  isL = ll > 0;

            Ecoh_z(ip,k) = mean(ec,'omitnan');
            Ebrd_z(ip,k) = mean(eb,'omitnan');
            if any(isR), Ecoh_R(ip,k) = mean(ec(isR),'omitnan'); Ebrd_R(ip,k) = mean(eb(isR),'omitnan'); end
            if any(isL), Ecoh_L(ip,k) = mean(ec(isL),'omitnan'); Ebrd_L(ip,k) = mean(eb(isL),'omitnan'); end

            if ~isempty(P_band)
                [~,loc] = ismember(oi, fo);
                lv = loc > 0;
                if any(lv)
                    widx = find(wsel);  widx = widx(gt);
                    pb = P_band(widx, loc(lv));
                    ebd = 0.5*rk*mean(pb,1);
                    Eband_z(ip,k) = mean(ebd,'omitnan');
                    Ecohx_z(ip,k) = mean(ec(lv),'omitnan');
                    rr = isR(lv);  lll = isL(lv);
                    if any(rr),  Eband_R(ip,k) = mean(ebd(rr),'omitnan');  end
                    if any(lll), Eband_L(ip,k) = mean(ebd(lll),'omitnan'); end
                end
            end

            if k == 1
                ph_surface(oi,ip) = atan2(CU(2,:),CU(1,:)).';
                % track points only
                if ip > 1 && ip <= nt+1
                    it = ip-1;
                    um = mean(Ur(MK(:,ip),wsel),1,'omitnan');
                    vm = mean(Vr(MK(:,ip),wsel),1,'omitnan');
                    nn = min(nw, numel(um));
                    u_surf_save(it,1:nn) = um(1:nn);
                    v_surf_save(it,1:nn) = vm(1:nn);
                    c0 = [cos(fv*0) sin(fv*0)];
                    uIc(it,oi) = (c0*CU).';
                    vIc(it,oi) = (c0*CV).';
                    if ~isempty(Ub) && isfinite(cidx_t(ip))
                        uBc(it,fo) = Ub(cidx_t(ip),:);
                        vBc(it,fo) = Vb(cidx_t(ip),:);
                    end
                end
            end
        end

        % track points only
        for ip = 2:nt+1
            it = ip-1;
            if ~isfinite(cidx_t(ip)), continue; end
            mm = MK(:,ip);
            u0p_save(it,k) = mean(Ur(mm,cidx_t(ip)),'omitnan');
            v0p_save(it,k) = mean(Vr(mm,cidx_t(ip)),'omitnan');
        end
    end
    clear Uc Vc
    fprintf('done\n');
end

%% remove the baseline, only above the mixed layer
bl_coh  = Ecoh_z(1,:).';
bl_band = Eband_z(1,:).';
NIKE_base_z   = bl_coh;
NIKE_base_col = safe_trapz(z, bl_coh);

NIKE_coherent_z_save  = nan(nt,nz);  NIKE_band_z_save  = nan(nt,nz);
NIKE_broadband_z_save = nan(nt,nz);  NIKE_cohx_z_save  = nan(nt,nz);
NIKE_coherent_z_right = nan(nt,nz);  NIKE_coherent_z_left = nan(nt,nz);
NIKE_band_z_right     = nan(nt,nz);  NIKE_band_z_left     = nan(nt,nz);
NIKE_broadband_z_right= nan(nt,nz);  NIKE_broadband_z_left= nan(nt,nz);

for it = 1:nt
    ip = it+1;
    if ~isfinite(MLD_m(it)), continue; end
    deep = z > MLD_m(it);
    bc = bl_coh;  bc(deep) = 0;  bc(~isfinite(bc)) = 0;
    bd = bl_band; bd(deep) = 0;  bd(~isfinite(bd)) = 0;
    NIKE_coherent_z_save(it,:)  = max(Ecoh_z(ip,:).' - bc, 0).';
    NIKE_cohx_z_save(it,:)      = max(Ecohx_z(ip,:).' - bc, 0).';
    NIKE_band_z_save(it,:)      = max(Eband_z(ip,:).' - bd, 0).';
    NIKE_broadband_z_save(it,:) = Ebrd_z(ip,:);
    NIKE_coherent_z_right(it,:) = max(Ecoh_R(ip,:).' - bc, 0).';
    NIKE_coherent_z_left(it,:)  = max(Ecoh_L(ip,:).' - bc, 0).';
    NIKE_band_z_right(it,:)     = max(Eband_R(ip,:).' - bd, 0).';
    NIKE_band_z_left(it,:)      = max(Eband_L(ip,:).' - bd, 0).';
    NIKE_broadband_z_right(it,:)= Ebrd_R(ip,:);
    NIKE_broadband_z_left(it,:) = Ebrd_L(ip,:);
end

%% fixed stations
% one entry in STN per station
mld_fallback = mean(MLD_m,'omitnan');
STN = struct([]);
for k = 1:nstn
    s  = st_slot{k};
    nw = numel(s);
    Sk = struct();
    Sk.kind    = st_kind{k};
    Sk.lat     = st_lat_l(k);
    Sk.lon     = st_lon_l(k);
    Sk.st_time = st_time_l(k);
    Sk.st_i    = st_i_l(k);
    Sk.tau     = tau_tc(st_i_l(k));
    Sk.time    = ep_t(s);
    Sk.MLD     = MLD_ep(s);
    Sk.N2      = N2_ep(s,:);
    Sk.rho     = rho_ep(s,:);
    Sk.NIKE_band_z      = nan(nw,nz);
    Sk.NIKE_coherent_z  = nan(nw,nz);
    Sk.NIKE_broadband_z = nan(nw,nz);
    Sk.NIKE_band_Jm2     = nan(nw,1);
    Sk.NIKE_coherent_Jm2 = nan(nw,1);
    Sk.NIKE_band_below_MLD_Jm2 = nan(nw,1);
    Sk.NIKE_band_below200_Jm2  = nan(nw,1);
    for iw = 1:nw
        ip = s(iw);
        mw = Sk.MLD(iw);
        if ~isfinite(mw), mw = mld_fallback; end
        deep = z > mw;
        bc = bl_coh;  bc(deep) = 0;  bc(~isfinite(bc)) = 0;
        bd = bl_band; bd(deep) = 0;  bd(~isfinite(bd)) = 0;
        pc = max(Ecoh_z(ip,:).'  - bc, 0);
        pd = max(Eband_z(ip,:).' - bd, 0);
        Sk.NIKE_coherent_z(iw,:)  = pc.';
        Sk.NIKE_band_z(iw,:)      = pd.';
        Sk.NIKE_broadband_z(iw,:) = Ebrd_z(ip,:);
        Sk.NIKE_coherent_Jm2(iw)  = safe_trapz(z,pc);
        Sk.NIKE_band_Jm2(iw)      = safe_trapz(z,pd);
        ia = isfinite(pd) & z <= mw;
        if sum(ia) >= 2
            Sk.NIKE_band_below_MLD_Jm2(iw) = ...
                Sk.NIKE_band_Jm2(iw) - trapz(z(ia),pd(ia));
        end
        j2 = isfinite(pd) & z >= 200;
        if sum(j2) >= 2
            Sk.NIKE_band_below200_Jm2(iw) = trapz(z(j2),pd(j2));
        end
    end
    if isempty(STN), STN = Sk; else, STN(k) = Sk; end
end

if nstn > 0
    time_wake = STN(1).time;
    MLD_wake  = STN(1).MLD;
    N2_wake   = STN(1).N2;
    rho_wake  = STN(1).rho;
    NIKE_band_z_wake       = STN(1).NIKE_band_z;
    NIKE_coherent_z_wake   = STN(1).NIKE_coherent_z;
    NIKE_broadband_z_wake  = STN(1).NIKE_broadband_z;
    NIKE_band_Jm2_wake     = STN(1).NIKE_band_Jm2;
    NIKE_coherent_Jm2_wake = STN(1).NIKE_coherent_Jm2;
    NIKE_band_below_MLD_Jm2_wake = STN(1).NIKE_band_below_MLD_Jm2;
    NIKE_band_below200_Jm2_wake  = STN(1).NIKE_band_below200_Jm2;
else
    time_wake = datetime.empty(0,1);
    MLD_wake = [];  N2_wake = [];  rho_wake = [];
    NIKE_band_z_wake = [];  NIKE_coherent_z_wake = [];
    NIKE_broadband_z_wake  = [];
    NIKE_band_Jm2_wake     = [];  NIKE_coherent_Jm2_wake = [];
    NIKE_band_below_MLD_Jm2_wake = [];  NIKE_band_below200_Jm2_wake = [];
end

% amplitude at 100 m two days after the mixed layer peak / amplitude in the mixed layer
if nstn > 0
    [~,k100] = min(abs(z - 100));
    fprintf('\n amplitude ratio at every station: %g m, 2 days after the mixed-layer maximum\n', z(k100));
    fprintf('  %-3s %-7s %7s %8s %8s %7s\n', ...
        'k','kind','tau','E_ML_pk','E_100_lag','ratio');
    for k = 1:nstn
        Sk = STN(k);
        tdk = days(Sk.time - Sk.time(1));
        if numel(tdk) < 4, continue; end
        dtk = median(diff(tdk));
        mlp = nan(numel(tdk),1);
        for iw = 1:numel(tdk)
            mw = Sk.MLD(iw);
            if ~isfinite(mw), mw = mld_fallback; end
            v = z <= mw & isfinite(Sk.NIKE_band_z(iw,:)).';
            if sum(v) >= 2, mlp(iw) = mean(Sk.NIKE_band_z(iw,v),'omitnan'); end
        end
        [pk_ml, j_ml] = max(mlp);
        jl = j_ml + round(2/dtk);
        if ~isfinite(pk_ml) || jl < 1 || jl > numel(tdk)
            fprintf('  %-3d %-7s %7.3f %8s %8s %7s  (off the record)\n', ...
                k, Sk.kind, Sk.tau, '--','--','--');
            continue
        end
        e100 = Sk.NIKE_band_z(jl,k100);
        fprintf('  %-3d %-7s %7.3f %8.1f %8.1f %6.0f%%\n', k, Sk.kind, Sk.tau, ...
            pk_ml, e100, 100*sqrt(max(e100,0)/max(pk_ml,eps)));
    end
end

%% column energy and how much is below the mixed layer (track)
NIKE_coherent_Jm2  = nan(nt,1); NIKE_band_Jm2 = nan(nt,1);
NIKE_broadband_Jm2 = nan(nt,1); NIKE_cohx_Jm2 = nan(nt,1);
NIKE_above_MLD_Jm2 = nan(nt,1); NIKE_below_MLD_Jm2 = nan(nt,1);
NIKE_band_above_MLD_Jm2 = nan(nt,1); NIKE_band_below_MLD_Jm2 = nan(nt,1);
NIKE_below200_Jm2  = nan(nt,1); NIKE_band_below200_Jm2 = nan(nt,1);
NIKE_coherent_right_Jm2 = nan(nt,1); NIKE_coherent_left_Jm2 = nan(nt,1);
NIKE_band_right_Jm2 = nan(nt,1);     NIKE_band_left_Jm2 = nan(nt,1);
NIKE_broadband_right_Jm2= nan(nt,1); NIKE_broadband_left_Jm2= nan(nt,1);
NIKE_deep_right_Jm2 = nan(nt,1);     NIKE_deep_left_Jm2 = nan(nt,1);
NIKE_centroid_m = nan(nt,1); NIKE_surface_frac = nan(nt,1);
Coherence_Ratio = nan(nt,1); Coherence_Ratio_band = nan(nt,1);
Asymmetry_Ratio = nan(nt,1); Asymmetry_Ratio_band = nan(nt,1);

for it = 1:nt
    if ~isfinite(MLD_m(it)), continue; end
    pc = NIKE_coherent_z_save(it,:).';
    pd = NIKE_band_z_save(it,:).';
    pb = NIKE_broadband_z_save(it,:).';

    NIKE_coherent_Jm2(it)  = safe_trapz(z,pc);
    NIKE_band_Jm2(it)      = safe_trapz(z,pd);
    NIKE_broadband_Jm2(it) = safe_trapz(z,pb);
    NIKE_coherent_right_Jm2(it) = safe_trapz(z,NIKE_coherent_z_right(it,:).');
    NIKE_coherent_left_Jm2(it)  = safe_trapz(z,NIKE_coherent_z_left(it,:).');
    NIKE_band_right_Jm2(it)     = safe_trapz(z,NIKE_band_z_right(it,:).');
    NIKE_band_left_Jm2(it)      = safe_trapz(z,NIKE_band_z_left(it,:).');
    NIKE_broadband_right_Jm2(it)= safe_trapz(z,NIKE_broadband_z_right(it,:).');
    NIKE_broadband_left_Jm2(it) = safe_trapz(z,NIKE_broadband_z_left(it,:).');

    ia = isfinite(pc) & z <= MLD_m(it);
    if sum(ia) >= 2
        NIKE_above_MLD_Jm2(it) = trapz(z(ia),pc(ia));
        NIKE_below_MLD_Jm2(it) = NIKE_coherent_Jm2(it) - NIKE_above_MLD_Jm2(it);
    end
    id = isfinite(pd) & z <= MLD_m(it);
    if sum(id) >= 2
        NIKE_band_above_MLD_Jm2(it) = trapz(z(id),pd(id));
        NIKE_band_below_MLD_Jm2(it) = NIKE_band_Jm2(it) - NIKE_band_above_MLD_Jm2(it);
    end
    i2 = isfinite(pc) & z >= 200;
    if sum(i2) >= 2, NIKE_below200_Jm2(it) = trapz(z(i2),pc(i2)); end
    j2 = isfinite(pd) & z >= 200;
    if sum(j2) >= 2, NIKE_band_below200_Jm2(it) = trapz(z(j2),pd(j2)); end

    ivR = isfinite(NIKE_coherent_z_right(it,:).') & z > MLD_m(it);
    if sum(ivR)>=2, NIKE_deep_right_Jm2(it) = trapz(z(ivR),NIKE_coherent_z_right(it,ivR).'); end
    ivL = isfinite(NIKE_coherent_z_left(it,:).') & z > MLD_m(it);
    if sum(ivL)>=2, NIKE_deep_left_Jm2(it) = trapz(z(ivL),NIKE_coherent_z_left(it,ivL).'); end

    vv = isfinite(pc);
    if sum(vv)>=2
        NIKE_centroid_m(it) = trapz(z(vv),z(vv).*pc(vv))/(NIKE_coherent_Jm2(it)+eps);
    end
    i50 = isfinite(pb) & z <= 50;
    if sum(i50)>=2
        NIKE_surface_frac(it) = trapz(z(i50),pb(i50))/(NIKE_broadband_Jm2(it)+eps);
    end

    Coherence_Ratio(it)      = NIKE_coherent_Jm2(it)/(NIKE_broadband_Jm2(it)+eps);
    NIKE_cohx_Jm2(it)        = safe_trapz(z, NIKE_cohx_z_save(it,:).');
    Coherence_Ratio_band(it) = NIKE_cohx_Jm2(it)/(NIKE_band_Jm2(it)+eps);

    if isfinite(NIKE_coherent_right_Jm2(it)) && isfinite(NIKE_coherent_left_Jm2(it)) && ...
       NIKE_coherent_left_Jm2(it)  > 0.10*NIKE_coherent_Jm2(it) && ...
       NIKE_coherent_right_Jm2(it) > 0.10*NIKE_coherent_Jm2(it)
        Asymmetry_Ratio(it) = min(NIKE_coherent_right_Jm2(it)/NIKE_coherent_left_Jm2(it),10);
    end
    if isfinite(NIKE_band_right_Jm2(it)) && isfinite(NIKE_band_left_Jm2(it)) && ...
       NIKE_band_left_Jm2(it)  > 0.10*NIKE_band_Jm2(it) && ...
       NIKE_band_right_Jm2(it) > 0.10*NIKE_band_Jm2(it)
        Asymmetry_Ratio_band(it) = min(NIKE_band_right_Jm2(it)/NIKE_band_left_Jm2(it),10);
    end
end

%% pass 3, wind
% track points only
fprintf('\n PASS 3, forcing\n');

t_e = nc_time(cfg.stress_file);
tau_x_all = ncread(cfg.stress_file,'iews');
tau_y_all = ncread(cfg.stress_file,'inss');
try
    lon_e = ncread(cfg.stress_file,'lon');  lat_e = ncread(cfg.stress_file,'lat');
catch
    lon_e = ncread(cfg.stress_file,'longitude'); lat_e = ncread(cfg.stress_file,'latitude');
end
[LonE,LatE] = meshgrid(lon_e, lat_e);
ovl = sum(t_e >= time_tc(1) & t_e <= time_tc(end));
fprintf('   stress: %s to %s, %d steps inside the track window\n', ...
    datestr(t_e(1)), datestr(t_e(end)), ovl);
if ovl == 0
    error('the stress file does not cover the track. Check the time units of the file.');
end

[sst_all, LonS, LatS, t_sst] = load_aux(cfg.sst_file,'sst');
[ohc_all, LonO, LatO, t_ohc] = load_aux(cfg.ohc_file,{'ohc','ohc700'});
[ust_all, LonSt,LatSt,t_st ] = load_aux(cfg.stokes_file,{'u_stokes','ust'});
[vst_all, ~,    ~,    ~    ] = load_aux(cfg.stokes_file,{'v_stokes','vst'});

WindStress_Nm2 = nan(nt,1); WindStress_right_Nm2 = nan(nt,1); WindStress_left_Nm2 = nan(nt,1);
WindPower_Wm2  = nan(nt,1); WindPower_right_Wm2  = nan(nt,1); WindPower_left_Wm2  = nan(nt,1);
WindPower_NI_Wm2 = nan(nt,1); WindPower_NIband_Wm2 = nan(nt,1);
phase_tau_uI_deg = nan(nt,1); phase_tau_uIband_deg = nan(nt,1);
uI_amp_surf = nan(nt,1); uIband_amp_surf = nan(nt,1);
SST_C = nan(nt,1); OHC_Jm2 = nan(nt,1); Stokes_ms = nan(nt,1); La_t = nan(nt,1);
f_tc = nan(nt,1); f_eff = nan(nt,1); zeta_save = nan(nt,1); strain_rate = nan(nt,1);
Inertial_hr = nan(nt,1); phase_sd_deg = nan(nt,1); n_cells_used = nan(nt,1);
heading_deg_save = heading_rad*180/pi;
Ri_save = nan(nt,nz-1); S2_save = nan(nt,nz-1);
Ri_Bulk_MLD = nan(nt,1); Ri_min_100m = nan(nt,1); Ri_med_100m = nan(nt,1);

for it = 1:nt
    ip = it+1;
    fr = 2*Omega*sind(lat_tc(it));
    fv = sign(fr)*max(abs(fr),1e-5); if fr==0, fv = 1e-5; end
    f_tc(it) = fv;  Inertial_hr(it) = 2*pi/abs(fv)/3600;

    mk = MK(:,ip);  mr = MKRu(:,ip);  ml = MKLu(:,ip);
    n_cells_used(it) = sum(mk);
    if ~any(mk), continue; end

    [de,ie] = min(abs(t_e - time_tc(it)));
    if de > hours(1.5)
        error('stress gap at %s (nearest %s, %.1f h)', ...
            datestr(time_tc(it)), datestr(t_e(ie)), hours(de));
    end
    tx = tau_x_all(:,:,ie).';  ty = tau_y_all(:,:,ie).';
    txu = interp2(LonE,LatE,tx,LonU,LatU,'linear');
    tyu = interp2(LonE,LatE,ty,LonU,LatU,'linear');
    tmag = hypot(txu,tyu);

    WindStress_Nm2(it)       = mean(tmag(mk),'omitnan');
    WindStress_right_Nm2(it) = mean(tmag(mr),'omitnan');
    WindStress_left_Nm2(it)  = mean(tmag(ml),'omitnan');

    u0 = double(U0full(uni,it));  v0 = double(V0full(uni,it));
    wp = txu.*u0 + tyu.*v0;
    WindPower_Wm2(it)       = mean(wp(mk),'omitnan');
    WindPower_right_Wm2(it) = mean(wp(mr),'omitnan');
    WindPower_left_Wm2(it)  = mean(wp(ml),'omitnan');

    ui = uIc(it,:).';  vi = vIc(it,:).';
    wpNI = txu.*ui + tyu.*vi;
    WindPower_NI_Wm2(it) = mean(wpNI(mk),'omitnan');
    uI_amp_surf(it) = mean(hypot(ui(mk),vi(mk)),'omitnan');

    ub = uBc(it,:).';  vb = vBc(it,:).';
    wpB = txu.*ub + tyu.*vb;
    WindPower_NIband_Wm2(it) = mean(wpB(mk),'omitnan');
    uIband_amp_surf(it) = mean(hypot(ub(mk),vb(mk)),'omitnan');

    a1 = atan2(mean(tyu(mk),'omitnan'), mean(txu(mk),'omitnan'));
    a2 = atan2(mean(vi(mk),'omitnan'),  mean(ui(mk),'omitnan'));
    phase_tau_uI_deg(it) = (mod(a1-a2+pi,2*pi)-pi)*180/pi;
    a3 = atan2(mean(vb(mk),'omitnan'),  mean(ub(mk),'omitnan'));
    phase_tau_uIband_deg(it) = (mod(a1-a3+pi,2*pi)-pi)*180/pi;

    pv = ph_surface(mk,ip);  pv = pv(isfinite(pv));
    if ~isempty(pv)
        Rbar = abs(mean(exp(1i*pv)));
        phase_sd_deg(it) = sqrt(max(-2*log(Rbar),0))*180/pi;
    end

    U2 = reshape(double(U0full(:,it)), ny, nx);
    V2 = reshape(double(V0full(:,it)), ny, nx);
    dym = 111e3*mean(diff(lat_g(iy)));
    dxm = 111e3*cosd(lat_tc(it))*mean(diff(lon_g(ix)));
    [du_dx,du_dy] = gradient(U2,dxm,dym);
    [dv_dx,dv_dy] = gradient(V2,dxm,dym);
    mk2 = reshape(MKfull(:,ip), ny, nx);
    zeta_save(it)  = mean(dv_dx(mk2)-du_dy(mk2),'omitnan');
    sn = mean(du_dx(mk2)-dv_dy(mk2),'omitnan');
    ss = mean(dv_dx(mk2)+du_dy(mk2),'omitnan');
    strain_rate(it) = hypot(sn,ss);
    f_eff(it) = fv + 0.5*zeta_save(it);

    du = diff(u0p_save(it,:).')./diff(z);
    dv = diff(v0p_save(it,:).')./diff(z);
    S2raw = du.^2+dv.^2;  S2 = max(S2raw,1e-7);
    S2_save(it,:) = S2.';
    N2row = N2_save(it,:).';
    Rirow = N2row./S2;
    bad = (N2row<1e-7)|(S2raw<1e-8)|~isfinite(Rirow)|(Rirow<1e-3)|(Rirow>1e4);
    Rirow(bad) = NaN;
    Ri_save(it,:) = Rirow.';
    [~,im2] = min(abs(z-MLD_m(it)));
    im2 = min(nz-1,max(1,im2));
    Ri_Bulk_MLD(it) = Rirow(im2);
    zc = z(1:nz-1);  Ri_u = Rirow(zc<=100);  Ri_u = Ri_u(isfinite(Ri_u));
    if numel(Ri_u)>=5
        Ri_min_100m(it) = prctile(Ri_u,5);  Ri_med_100m(it) = median(Ri_u);
    elseif ~isempty(Ri_u)
        Ri_min_100m(it) = min(Ri_u);        Ri_med_100m(it) = median(Ri_u);
    end

    SST_C(it)   = sample_aux(sst_all,LonS,LatS,t_sst,time_tc(it),lon_tc(it),lat_tc(it),-273.15);
    OHC_Jm2(it) = sample_aux(ohc_all,LonO,LatO,t_ohc,time_tc(it),lon_tc(it),lat_tc(it),0)*1e7;
    us = sample_aux(ust_all,LonSt,LatSt,t_st,time_tc(it),lon_tc(it),lat_tc(it),0);
    vs = sample_aux(vst_all,LonSt,LatSt,t_st,time_tc(it),lon_tc(it),lat_tc(it),0);
    Stokes_ms(it) = hypot(us,vs);
    ustar = sqrt(WindStress_Nm2(it)/rho0);
    if isfinite(Stokes_ms(it)) && isfinite(ustar) && Stokes_ms(it) > 0
        La_t(it) = sqrt(ustar/Stokes_ms(it));
    end
end

%% wind work, with both currents
% this adds up along the track, so it is not the work on one water column
t_s = seconds(time_tc - time_tc(1));
WindPower_signed = WindPower_NI_Wm2;  WindPower_signed(~isfinite(WindPower_signed)) = 0;
WindWork_signed_Jm2 = cumtrapz(t_s, WindPower_signed);
WindPower_pos = WindPower_signed;  WindPower_pos(WindPower_pos<0) = 0;
WindWork_pos_Jm2 = cumtrapz(t_s, WindPower_pos);

WPb = WindPower_NIband_Wm2;  WPb(~isfinite(WPb)) = 0;
WindWork_band_signed_Jm2 = cumtrapz(t_s, WPb);
WPbp = WPb;  WPbp(WPbp<0) = 0;
WindWork_band_pos_Jm2 = cumtrapz(t_s, WPbp);

% change in the moving disk, not at a fixed point
dNIKE_dt_Wm2 = gradient(NIKE_broadband_Jm2, t_s);

%% horizontal wavelength from the phase gradient
lam_h_km = nan(nt,1); k_h_perkm = nan(nt,1);
dlonm = mean(diff(lon_g(ix)));  dlatm = mean(diff(lat_g(iy)));
for it = 1:nt
    W = nan(ncell,1);
    W(uni) = uBc(it,:).' + 1i*vBc(it,:).';
    Wf = reshape(W, ny, nx);
    if all(~isfinite(Wf(:))), continue; end
    dxkm = dlonm*111.32*cosd(lat_tc(it));
    dykm = dlatm*110.57;
    [dWx,dWy] = gradient(Wf,dxkm,dykm);
    kx = imag(dWx./Wf);  ky = imag(dWy./Wf);
    kh = hypot(kx,ky);
    m = reshape(MKfull(:,it+1),ny,nx) & isfinite(kh) & abs(Wf) > 1e-4;
    if sum(m(:)) < 20, continue; end
    kk2 = median(kh(m),'omitnan');
    k_h_perkm(it) = kk2;
    if kk2 > 0, lam_h_km(it) = 2*pi/kk2; end
end

%% print results
fprintf('\n=================== %s ===================\n', cfg.name);
fprintf('Peak NIKE coherent (f-fit) : %.2f kJ/m2\n', max(NIKE_coherent_Jm2)/1000);
fprintf('Peak NIKE band-passed      : %.2f kJ/m2\n', max(NIKE_band_Jm2)/1000);
fprintf('Peak NIKE windowed         : %.2f kJ/m2\n', max(NIKE_broadband_Jm2)/1000);
fprintf('Rc, fit / windowed energy  : %.3f\n', mean(Coherence_Ratio,'omitnan'));
fprintf('Rc, fit / band-passed      : %.3f\n', ...
    mean(NIKE_cohx_Jm2,'omitnan')/max(mean(NIKE_band_Jm2,'omitnan'),eps));
fb = nan(nt,2);  Fz = {NIKE_coherent_z_save, NIKE_band_z_save};  b2 = nan(1,2);
for e = 1:2
    for it = 1:nt
        if ~isfinite(MLD_m(it)), continue; end
        p = Fz{e}(it,:).';  a0 = layer_integral(z,p,0,Hmax);
        if a0 > 0, fb(it,e) = layer_integral(z,p,MLD_m(it),Hmax)/a0; end
    end
    p = mean(Fz{e},1,'omitnan').';  b2(e) = layer_integral(z,p,200,Hmax)/layer_integral(z,p,0,Hmax);
end
fprintf('Below mixed layer fit/band : %.1f %% / %.1f %%   (mean over the timesteps)\n', ...
    100*mean(fb(:,1),'omitnan'), 100*mean(fb(:,2),'omitnan'));
fprintf('Below 200 m       fit/band : %.1f %% / %.1f %%   (time-mean profile)\n', 100*b2);

%% fixed station 1
fprintf('\n--- FIXED STATION ---\n');
if nwake < 8 || all(~isfinite(NIKE_band_Jm2_wake))
    fprintf('no usable station block (%d points)\n', nwake);
else
    fprintf('%.2f N %.2f E, %s to %s, %d points\n', st_lat, st_lon, ...
        datestr(time_wake(1),'dd-mmm HH:MM'), ...
        datestr(time_wake(end),'dd-mmm HH:MM'), nwake);
    pk_trk = max(NIKE_band_Jm2);
    pk_stn = max(NIKE_band_Jm2_wake);
    fprintf('Peak band column: station %.2f kJ/m2 vs track %.2f kJ/m2 (%.0f%%)\n', ...
        pk_stn/1000, pk_trk/1000, 100*pk_stn/max(pk_trk,eps));
    if pk_stn < 0.10*pk_trk
        fprintf('The station holds less than 10%% of the track peak. No fit is made.\n');
    else
        bML = 100*mean(NIKE_band_below_MLD_Jm2_wake./(NIKE_band_Jm2_wake+eps),'omitnan');
        b200= 100*mean(NIKE_band_below200_Jm2_wake ./(NIKE_band_Jm2_wake+eps),'omitnan');
        fprintf('Below-ML / below-200m, station mean: %.1f %% / %.2f %%\n', bML, b200);
        [rate, nlev, r2w, zlo, zhi, nedge] = ...
            tmax_rate(z, time_wake, NIKE_band_z_wake, 45, 250);
        if isfinite(rate)
            fprintf('Descent of the band-energy maximum: %+.1f m/day', rate);
            fprintf('  (%d levels %g-%g m, R2 %.2f)\n', nlev, zlo, zhi, r2w);
            if nedge > 0
                fprintf('%d level(s) peak at an end of the record and are left out.\n', nedge);
            end
        else
            fprintf('Descent: too few levels to fit.\n');
        end
    end
end

fprintf('\n--- FORCING ---\n');
fprintf('Mean / max wind stress     : %.4f / %.4f N/m2\n', ...
    mean(WindStress_Nm2,'omitnan'), max(WindStress_Nm2));
[~,ipk] = max(WindStress_Nm2);
fprintf('Stress peaks at            : %s\n', datestr(time_tc(ipk)));
fprintf('Mean tau.u_I   f-fit / band: %.4f / %.4f W/m2\n', ...
    mean(WindPower_NI_Wm2,'omitnan'), mean(WindPower_NIband_Wm2,'omitnan'));
iw2 = find(isfinite(WindWork_signed_Jm2),1,'last');
fprintf('Cum WW signed  f-fit / band: %+.2f / %+.2f kJ/m2\n', ...
    WindWork_signed_Jm2(iw2)/1000, WindWork_band_signed_Jm2(iw2)/1000);
fprintf('BUDGET peakNIKE/cumWW      : %.2f (f-fit) | %.2f (band)  [along-track input]\n', ...
    max(NIKE_coherent_Jm2)/max(WindWork_signed_Jm2(iw2),eps), ...
    max(NIKE_band_Jm2)/max(WindWork_band_signed_Jm2(iw2),eps));
pvp = phase_tau_uI_deg(isfinite(phase_tau_uI_deg));
pvb = phase_tau_uIband_deg(isfinite(phase_tau_uIband_deg));
fprintf('Median phase   f-fit / band: %.1f / %.1f deg\n', median(pvp), median(pvb));
fprintf('\n--- OTHER ---\n');
fprintf('Mean MLD / ILD / BLT       : %.1f / %.1f / %.1f m\n', ...
    mean(MLD_m,'omitnan'), mean(ILD_m,'omitnan'), mean(BLT_m,'omitnan'));
fprintf('Mean La_t                  : %.3f\n', mean(La_t,'omitnan'));
fprintf('Horizontal wavelength      : median %.0f km (IQR %.0f-%.0f)\n', ...
    median(lam_h_km,'omitnan'), prctile(lam_h_km,25), prctile(lam_h_km,75));
fprintf('=====================================================\n');

%% save
save(fullfile(OUT,cfg.out_mat), ...
    'z','time_tc','lat_tc','lon_tc','heading_deg_save', ...
    'NIKE_coherent_Jm2','NIKE_broadband_Jm2','NIKE_band_Jm2','NIKE_cohx_Jm2', ...
    'NIKE_coherent_z_save','NIKE_broadband_z_save','NIKE_band_z_save', ...
    'NIKE_cohx_z_save', ...
    'NIKE_coherent_z_right','NIKE_coherent_z_left', ...
    'NIKE_band_z_right','NIKE_band_z_left', ...
    'NIKE_broadband_z_right','NIKE_broadband_z_left', ...
    'NIKE_coherent_right_Jm2','NIKE_coherent_left_Jm2', ...
    'NIKE_band_right_Jm2','NIKE_band_left_Jm2', ...
    'NIKE_broadband_right_Jm2','NIKE_broadband_left_Jm2', ...
    'NIKE_deep_right_Jm2','NIKE_deep_left_Jm2', ...
    'NIKE_above_MLD_Jm2','NIKE_below_MLD_Jm2', ...
    'NIKE_band_above_MLD_Jm2','NIKE_band_below_MLD_Jm2', ...
    'NIKE_below200_Jm2','NIKE_band_below200_Jm2', ...
    'NIKE_centroid_m','NIKE_surface_frac', ...
    'MLD_m','ILD_m','BLT_m','ML_Buoyancy', ...
    'rho_save','N2_save','Ri_save','S2_save', ...
    'Ri_Bulk_MLD','Ri_min_100m','Ri_med_100m', ...
    'SST_C','OHC_Jm2','Stokes_ms','La_t', ...
    'WindStress_Nm2','WindStress_right_Nm2','WindStress_left_Nm2', ...
    'WindPower_Wm2','WindPower_right_Wm2','WindPower_left_Wm2', ...
    'WindPower_NI_Wm2','WindPower_NIband_Wm2', ...
    'WindPower_signed','WindPower_pos', ...
    'WindWork_signed_Jm2','WindWork_pos_Jm2', ...
    'WindWork_band_signed_Jm2','WindWork_band_pos_Jm2','dNIKE_dt_Wm2', ...
    'Coherence_Ratio','Coherence_Ratio_band', ...
    'Asymmetry_Ratio','Asymmetry_Ratio_band', ...
    'f_tc','f_eff','zeta_save','strain_rate','Inertial_hr', ...
    'phase_tau_uI_deg','phase_tau_uIband_deg', ...
    'uI_amp_surf','uIband_amp_surf','phase_sd_deg','n_cells_used', ...
    'u_surf_save','v_surf_save','lam_h_km','k_h_perkm', ...
    'NIKE_base_z','NIKE_base_col', ...
    ... % fixed station 1
    'st_lat','st_lon','st_time','st_i','tau_tc', ...
    ... % all fixed stations
    'STN','st_kind','st_slot','nstn','N_TOP_STN','OFFSET_KM', ...
    'st_lat_l','st_lon_l','st_time_l','st_i_l', ...
    'time_wake','MLD_wake','N2_wake','rho_wake', ...
    'NIKE_band_z_wake','NIKE_coherent_z_wake','NIKE_broadband_z_wake', ...
    'NIKE_band_Jm2_wake','NIKE_coherent_Jm2_wake', ...
    'NIKE_band_below_MLD_Jm2_wake','NIKE_band_below200_Jm2_wake', ...
    'is_wake','WAKE_DAYS','MIN_WAKE_DAYS', ...
    'BAND','BAND_ORDER','WIN_HR','BASELINE_DAYS','PAD_DAYS', ...
    'R_NI','DELTA_RHO','DELTA_T','f_mean','f_cpd', ...
    '-v7.3');
fprintf('saved: %s\n', cfg.out_mat);

end  % STORM_LIST

fprintf('\nall done\n');

%% functions
function ok = station_is_deep(lonq, latq, tq, lon_g, lat_g, idz, nz, z, ...
                              ts_files, ts_times, ts_fidx, ts_tidx)
% true if there is water down to 200 m here
% (to skip land and shelf)
    ok = false;
    jx = find(lon_g >= lonq-0.5 & lon_g <= lonq+0.5);
    jy = find(lat_g >= latq-0.5 & lat_g <= latq+0.5);
    if isempty(jx)||isempty(jy), return; end
    [fi,ti] = find_time(ts_times, ts_fidx, ts_tidx, tq);
    if isempty(fi), return; end
    fnT = fullfile(ts_files(fi).folder, ts_files(fi).name);
    try
        tb = ncread(fnT,'water_temp',[jx(1) jy(1) idz(1) ti], ...
                    [numel(jx) numel(jy) nz 1]);
    catch
        return
    end
    Tp = squeeze(mean(tb,[1 2],'omitnan'));
    if size(Tp,1)==1, Tp = Tp.'; end
    ok = any(isfinite(Tp) & z >= 200);
end

function [rate, nlev, r2, zlo, zhi, nedge] = tmax_rate(z, t, E, zmin, zmax)
% how fast the energy maximum goes down: time of the peak at each level against depth
% levels that peak at the first or last step are not used
    rate = NaN; nlev = 0; r2 = NaN; zlo = NaN; zhi = NaN; nedge = 0;
    iz = find(z >= zmin & z <= zmax);
    nts = numel(t);
    if nts < 8 || numel(iz) < 3, return; end
    td = days(t - t(1));
    pkT = nan(numel(iz),1);  pkE = nan(numel(iz),1);
    for j = 1:numel(iz)
        e = E(:,iz(j));
        if all(~isfinite(e)), continue; end
        [pk,k] = max(e);
        pkE(j) = pk;
        if k <= 2 || k >= nts-1, nedge = nedge + 1; continue; end
        y1 = e(k-1); y2 = e(k); y3 = e(k+1);
        den = y1 - 2*y2 + y3;
        dk = 0;
        if den ~= 0, dk = max(min(0.5*(y1-y3)/den, 0.5), -0.5); end
        pkT(j) = td(k) + dk*median(diff(td));
    end
    keep = isfinite(pkT) & isfinite(pkE) & pkE > 0.10*max(pkE);
    if sum(keep) < 3, return; end
    zk = z(iz(keep));  tk = pkT(keep);  n = numel(zk);
    X = [ones(n,1), tk(:)];
    b = X \ zk(:);
    rate = b(2);  nlev = n;  zlo = min(zk);  zhi = max(zk);
    res = zk(:) - X*b;
    r2  = 1 - sum(res.^2)/max(sum((zk(:)-mean(zk)).^2), eps);
end

function hr = compute_heading(lat, lon, win)
    n = numel(lat);  hr = nan(n,1);
    for i = 1:n
        if i==1,      dla = lat(2)-lat(1);      dlo = lon(2)-lon(1);
        elseif i==n,  dla = lat(n)-lat(n-1);    dlo = lon(n)-lon(n-1);
        else,         dla = lat(i+1)-lat(i-1);  dlo = lon(i+1)-lon(i-1);
        end
        hr(i) = atan2(dla*111, dlo*111*cosd(lat(i)));
    end
    hr = movmean(unwrap(hr), win, 'omitnan');
end

function [times, fidx, tidx] = index_time_axis(files)
    times = datetime.empty(0,1);  fidx = [];  tidx = [];
    for i = 1:numel(files)
        fn = fullfile(files(i).folder, files(i).name);
        try
            tv = ncread(fn,'time');
            ti = ncinfo(fn,'time');
            un = '';
            for a = 1:numel(ti.Attributes)
                if strcmpi(ti.Attributes(a).Name,'units'), un = ti.Attributes(a).Value; end
            end
            tok = regexp(un,'hours since\s+([\d\-]+)[ T]([\d:]+)','tokens','once');
            if isempty(tok)
                tok = regexp(un,'hours since\s+([\d\-]+)','tokens','once');
                t0 = datetime(tok{1},'InputFormat','yyyy-MM-dd');
            else
                t0 = datetime([tok{1} ' ' tok{2}],'InputFormat','yyyy-MM-dd HH:mm:ss');
            end
            ttv = t0 + hours(double(tv(:)));
            times = [times; ttv];
            fidx  = [fidx;  repmat(i,numel(ttv),1)];
            tidx  = [tidx;  (1:numel(ttv)).'];
        catch
        end
    end
    [times,o] = sort(times);  fidx = fidx(o);  tidx = tidx(o);
end

function [fi, ti] = find_time(times, fidx, tidx, target)
    fi = []; ti = [];
    if isempty(times), return; end
    [d,k] = min(abs(times - target));
    if d <= minutes(90), fi = fidx(k); ti = tidx(k); end
end

function Y = detrend_cols(X)
    Y = X;  n = size(X,1);  t = (1:n).';
    for c = 1:size(X,2)
        gg = isfinite(X(:,c));
        if sum(gg) >= 3
            p = polyfit(t(gg), X(gg,c), 1);
            Y(gg,c) = X(gg,c) - polyval(p, t(gg));
        end
    end
end

function d = mld_density(z, rho, dcrit)
    [~,i0] = min(abs(z-10));
    while i0 <= numel(rho) && ~isfinite(rho(i0)), i0 = i0+1; end
    if i0 > numel(rho), d = NaN; return; end
    k = find(z > z(i0) & rho > rho(i0)+dcrit, 1, 'first');
    if isempty(k)
        k = find(isfinite(rho),1,'last');  d = z(k);
    else
        if k > 1
            f = (rho(i0)+dcrit - rho(k-1))/(rho(k)-rho(k-1)+eps);
            d = z(k-1) + f*(z(k)-z(k-1));
        else
            d = z(k);
        end
    end
end

function d = mld_temperature(z, T, dT)
    [~,i0] = min(abs(z-10));
    while i0 <= numel(T) && ~isfinite(T(i0)), i0 = i0+1; end
    if i0 > numel(T), d = NaN; return; end
    k = find(z > z(i0) & T < T(i0)-dT, 1, 'first');
    if isempty(k)
        k = find(isfinite(T),1,'last');  d = z(k);
    else
        if k > 1
            f = (T(i0)-dT - T(k-1))/(T(k)-T(k-1)+eps);
            d = z(k-1) + f*(z(k)-z(k-1));
        else
            d = z(k);
        end
    end
end

function s = layer_integral(z, p, a, b)
% integral of the profile from depth a to depth b
    v = isfinite(p);  s = NaN;  if sum(v) < 2, return; end
    z = z(v);  p = p(v);  b = min(b,z(end));  s = 0;  if b <= a, return; end
    x = [a; z(z > a & z < b); b];  s = trapz(x, interp1(z,p,x));
end

function I = safe_trapz(z, p)
    v = isfinite(p);
    if sum(v) >= 2, I = trapz(z(v), p(v)); else, I = NaN; end
end

function [A, Lo, La, tt] = load_aux(file, vnames)
    if ischar(vnames), vnames = {vnames}; end
    A = [];
    for i = 1:numel(vnames)
        try, A = ncread(file, vnames{i}); break; catch, end
    end
    try
        lo = ncread(file,'lon');  la = ncread(file,'lat');
    catch
        lo = ncread(file,'longitude'); la = ncread(file,'latitude');
    end
    [Lo,La] = meshgrid(lo,la);
    tt = datetime.empty(0,1);
    if ndims(A) == 3
        try
            tt = nc_time(file);
        catch ME
            warning('load_aux: no usable time axis for %s (%s). Field skipped.', ...
                file, ME.message);
        end
    end
end

function val = sample_aux(A, Lo, La, tt, target, lon_q, lat_q, offset)
    val = NaN;
    if isempty(A), return; end
    if ndims(A) == 3
        if isempty(tt), return; end
        [d,k] = min(abs(tt - target));
        if d > hours(36), return; end
        Ssl = A(:,:,k).';
    else
        Ssl = A.';
    end
    if min(Lo(:)) >= 0, lon_q = mod(lon_q,360); end
    val = interp2(Lo, La, Ssl, lon_q, lat_q) + offset;
    if isnan(val)
        val = interp2(Lo, La, Ssl, lon_q, lat_q, 'nearest') + offset;
    end
end

function cfg = get_storm_config(storm_id,data)
% files of each storm, change the names here if yours are different
    base_hycom  = [data '/HYCOM/'];
    base_track  = [data '/IMD/'];
    base_stress = [data '/Stress/'];
    base_curr   = [data '/Currents/'];
    base_ohc    = [data '/INCOIS_OHC/'];

    switch upper(storm_id)
        case 'KYARR'
            cfg.name='KYARR'; cfg.heading_smooth_window=3;
            cfg.uv_path=[base_hycom 'Kyarr_UV3Z/']; cfg.ts_path=[base_hycom 'Kyarr_TS3Z/'];
            cfg.track_path=[base_track 'Kyarr.csv'];
            cfg.stress_file=[base_stress 'Kyarr/era5_hourly_stress_KYARR_FINAL.nc'];
            cfg.stokes_file=[base_curr 'Kyarr/ocean_stokes_kyarr.nc'];
            cfg.sst_file   =[base_curr 'Kyarr/ocean_sst_kyarr.nc'];
            cfg.ohc_file   =[base_ohc  'Kyarr/2019_20_ohc700.nc'];
            cfg.out_mat='KYARR_V21.mat';
        case 'AMPHAN'
            cfg.name='AMPHAN'; cfg.heading_smooth_window=3;
            cfg.uv_path=[base_hycom 'Amphan_UV3Z/']; cfg.ts_path=[base_hycom 'Amphan_TS3Z/'];
            cfg.track_path=[base_track 'Amphan.csv'];
            cfg.stress_file=[base_stress 'Amphan/era5_hourly_stress_FINAL.nc'];
            cfg.stokes_file=[base_curr 'Amphan/ocean_stokes.nc'];
            cfg.sst_file   =[base_curr 'Amphan/ocean_sst.nc'];
            cfg.ohc_file   =[base_ohc  'Amphan/ohc700_May2020.nc'];
            cfg.out_mat='AMPHAN_V21.mat';
        case 'FANI'
            cfg.name='FANI'; cfg.heading_smooth_window=5;
            cfg.uv_path=[base_hycom 'Fani_UV3Z/']; cfg.ts_path=[base_hycom 'Fani_TS3Z/'];
            cfg.track_path=[base_track 'Fani.csv'];
            cfg.stress_file=[base_stress 'Fani/era5_hourly_stress_FANI_FINAL.nc'];
            cfg.stokes_file=[base_curr 'Fani/ocean_stokes_fani.nc'];
            cfg.sst_file   =[base_curr 'Fani/ocean_sst_fani.nc'];
            cfg.ohc_file   =[base_ohc  'Fani/2019_20_ohc700.nc'];
            cfg.out_mat='FANI_V21.mat';
        case 'TAUKTAE'
            cfg.name='TAUKTAE'; cfg.heading_smooth_window=5;
            cfg.uv_path=[base_hycom 'Tauktae_UV3Z/']; cfg.ts_path=[base_hycom 'Tauktae_TS3Z/'];
            cfg.track_path=[base_track 'Tauktae.csv'];
            cfg.stress_file=[base_stress 'Tauktae/era5_hourly_stress_TAUKTAE_FINAL.nc'];
            cfg.stokes_file=[base_curr 'tauktae/ocean_stokes_tauktae.nc'];
            cfg.sst_file   =[base_curr 'tauktae/ocean_sst_tauktae.nc'];
            cfg.ohc_file   =[base_ohc  'tauktae/2021_22_ohc700.nc'];
            cfg.out_mat='TAUKTAE_V21.mat';
        otherwise
            error('Unknown STORM_ID: %s', storm_id);
    end
end

function t = nc_time(file, varname)
% reads the time axis using the unit written in the file (days since ..., hours since ...)
    if nargin < 2 || isempty(varname)
        cand = {'valid_time','time','TIME','t'};
    else
        cand = {varname};
    end

    vn = '';
    raw = [];
    for i = 1:numel(cand)
        try
            raw = double(ncread(file, cand{i}));
            vn  = cand{i};
            break;
        catch
        end
    end
    if isempty(vn)
        error('nc_time: no time variable found in %s', file);
    end

    units = '';
    ti = ncinfo(file, vn);
    for a = 1:numel(ti.Attributes)
        if strcmpi(ti.Attributes(a).Name, 'units')
            units = ti.Attributes(a).Value;
        end
    end
    if isempty(units)
        error(['nc_time: variable "%s" in %s has no units attribute, so the ' ...
               'epoch cannot be determined. Inspect the file before proceeding.'], vn, file);
    end

    tok = regexp(units, '^\s*(\w+)\s+since\s+([\d\-]+)[ T]?([\d:]*)', 'tokens', 'once');
    if isempty(tok)
        error('nc_time: could not parse units "%s" in %s', units, file);
    end

    unitword = lower(tok{1});
    datepart = tok{2};
    timepart = tok{3};

    if isempty(timepart)
        t0 = datetime(datepart, 'InputFormat', 'yyyy-MM-dd');
    else
        c = sum(timepart == ':');
        if c == 1, timepart = [timepart ':00']; end
        t0 = datetime([datepart ' ' timepart], 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
    end

    switch unitword
        case {'seconds','second','secs','sec','s'}
            t = t0 + seconds(raw);
        case {'minutes','minute','mins','min'}
            t = t0 + minutes(raw);
        case {'hours','hour','hrs','hr','h'}
            t = t0 + hours(raw);
        case {'days','day','d'}
            t = t0 + days(raw);
        otherwise
            error('nc_time: unrecognised time unit "%s" in %s', unitword, file);
    end

    t = t(:);

    % check that the dates make sense
    if any(t < datetime(1950,1,1)) || any(t > datetime(2050,1,1))
        alt = '';
        for e = {datetime(1970,1,1), datetime(1900,1,1)}
            for u = {@days, @hours, @seconds}
                tc = e{1} + u{1}(raw);
                if all(tc >= datetime(1950,1,1)) && all(tc <= datetime(2050,1,1))
                    alt = sprintf(' Values are consistent with "%s since %s".', ...
                        func2str(u{1}), datestr(e{1},'yyyy-mm-dd'));
                    break
                end
            end
            if ~isempty(alt), break, end
        end
        warning(['nc_time: "%s" in %s gives %s to %s, which is outside 1950-2050. ' ...
                 'The declared epoch and the stored values probably disagree.%s'], ...
                 vn, file, datestr(t(1)), datestr(t(end)), alt);
    end
end
