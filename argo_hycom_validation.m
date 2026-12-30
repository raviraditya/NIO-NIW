% Compares HYCOM with the Argo profiles (Table S1, Figure S2)
% uses only good Argo data (flag 1 or 2), adjusted values when available
% each profile is matched with HYCOM within 50 km and 3 hours
% saves all_qc.txt (used by nike_figures_supplement.m) and ARGO_QC.mat

clc; clear; close all;

DATA_DIR  = 'results';   % mat files from the main analysis
ARGO_DIR  = 'data/ARGO';     % one folder per storm with the *_prof.nc files
HYCOM_DIR = 'data/HYCOM';
OUT_DIR   = 'results';

STORM = {'KYARR','AMPHAN','FANI','TAUKTAE'};
AFOL  = {'Kyarr','Amphan','Fani','Tauktae'};
HFOL  = {'Kyarr_TS3Z','Amphan_TS3Z','Fani_TS3Z','Tauktae_TS3Z'};
DIST  = [150 300 500 Inf];   % km from the track

if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end
fid = fopen(fullfile(OUT_DIR,'all_qc.txt'),'w');  if fid < 0, error('cannot write in %s',OUT_DIR); end
R = struct();
for s = 1:4
    V = load(fullfile(DATA_DIR,[STORM{s} '_V21.mat']),'lat_tc','lon_tc');  la0 = V.lat_tc(:);  lo0 = V.lon_tc(:);
    [fn,tm,ti] = hycom_times(fullfile(HYCOM_DIR,HFOL{s}));
    lon = double(ncread(fn{1},'lon'));  lat = double(ncread(fn{1},'lat'));  zh = double(ncread(fn{1},'depth'));  nz = sum(zh <= 700);  zh = zh(1:nz);  zh = zh(:);
    p = fullfile(ARGO_DIR,AFOL{s});  d = dir(fullfile(p,'*_prof.nc'));  if isempty(d), error('no *_prof.nc in %s',p); end
    fprintf('\n=== %s: %d Argo files, HYCOM box %.1f-%.1fN %.1f-%.1fE ===\n',STORM{s},numel(d),min(lat),max(lat),min(lon),max(lon));
    A = [];  cnt = zeros(1,6);   % counters: matched, bad position, not primary, mode R / A / D
    for k = 1:numel(d)
        f = fullfile(p,d(k).name);
        try, Q = read_argo_file(f); catch err, fprintf('  %s left out: %s\n',d(k).name,err.message);  continue; end
        for i = 1:numel(Q.t)
            if ~isfinite(Q.t(i)+Q.la(i)+Q.lo(i)), continue; end
            [dt,q] = min(abs(tm-Q.t(i)));  if dt > 3/24, continue; end
            [~,ix] = min(abs(lon-Q.lo(i)));  [~,iy] = min(abs(lat-Q.la(i)));
            if dist_km(Q.la(i),Q.lo(i),lat(iy),lon(ix)) > 50, continue; end
            new = nan(1,6);  m = 1+(Q.mode(i) == 'A')+2*(Q.mode(i) == 'D');
            if m > 1, a = Q.P1(:,i);  b = Q.T1(:,i);  c = Q.S1(:,i);  g = Q.g1(:,i);  h = Q.h1(:,i);
            else, a = Q.Pr(:,i);  b = Q.Tr(:,i);  c = Q.Sr(:,i);  g = Q.g0(:,i);  h = Q.h0(:,i); end
            c(~h) = NaN;  o = g & isfinite(a) & isfinite(b);
            if ~Q.pos(i), cnt(2) = cnt(2)+1; elseif ~Q.prim(i), cnt(3) = cnt(3)+1;
            elseif sum(o) >= 5, new = compare(a(o),b(o),c(o),[],fn{q},ix,iy,ti(q),zh); end
            if ~isfinite(new(1)), continue; end
            cnt(1) = cnt(1)+1;  cnt(3+m) = cnt(3+m)+1;
            A(end+1,:) = [Q.t(i) Q.la(i) Q.lo(i) min(dist_km(Q.la(i),Q.lo(i),la0,lo0)) Q.wmo(i) m new];
        end
    end
    fprintf('  left out: %d bad position or date, %d not primary sampling. Kept by mode: R %d, A %d, D %d\n',cnt(2:6));
    fprintf('  km from track | T: n bias RMSE r | S: n bias RMSE r median | layer: n bias RMSE r | floats\n');
    for q = 1:numel(DIST)
        o = A(:,4) <= DIST(q);  x = stats(A(o,7:12));  w = numel(unique(A(o,5)));
        fprintf('  %8.0f | %4d %+.3f %.3f %.2f | %4d %+.3f %.3f %.2f %+.3f | %4d %+.2f %.2f %.2f | %d\n',DIST(q),x,w);
    end
    B = A;
    fprintf(fid,'HYCOM vs ARGO FULL VALIDATION REPORT\nCyclone %s\n\nPER-PROFILE COLOCATION TABLE\n%s\n',STORM{s},repmat('-',1,110));
    fprintf(fid,'%-4s %-8s %-9s %-10s %-9s %-5s %-8s %-8s %-8s %-8s %-8s %-8s\n','idx','lat','lon','wmo','trackkm','mode','T5a','T5h','S5a','S5h','MLDa','MLDh');
    for i = 1:size(B,1), fprintf(fid,'%-4d %-8.3f %-9.3f %-10.0f %-9.1f %-5d %-8.3f %-8.3f %-8.3f %-8.3f %-8.2f %-8.2f\n',i,B(i,[2 3 5 4 6 7:12])); end
    fprintf(fid,'%s\nOUTPUT FILES\n\n',repmat('-',1,110));
    R.(STORM{s}) = A;
end
fclose(fid);
COLS = {'time','lat','lon','km_from_track','wmo','mode_1R_2A_3D','T5a','T5h','S5a','S5h','MLDa','MLDh'};
save(fullfile(OUT_DIR,'ARGO_QC.mat'),'R','COLS','DIST');
fprintf('\nSaved ARGO_QC.mat and all_qc.txt in %s\n',OUT_DIR);

%% functions
function Q = read_argo_file(f)
    g = @(v) double(ncread(f,v));  Q.t = g('JULD')+datenum(1950,1,1);  Q.la = g('LATITUDE');  Q.lo = g('LONGITUDE');  n = numel(Q.t);
    Q.Pr = g('PRES');  Q.Tr = g('TEMP');  Q.Sr = g('PSAL');  sz = size(Q.Pr);
    try, Q.P1 = g('PRES_ADJUSTED');  Q.T1 = g('TEMP_ADJUSTED');  Q.S1 = g('PSAL_ADJUSTED'); catch, Q.P1 = nan(sz);  Q.T1 = Q.P1;  Q.S1 = Q.P1; end
    a = good(f,'PRES_QC',sz) & good(f,'TEMP_QC',sz);  Q.g0 = a;  Q.h0 = a & good(f,'PSAL_QC',sz);
    a = good(f,'PRES_ADJUSTED_QC',sz) & good(f,'TEMP_ADJUSTED_QC',sz);  Q.g1 = a;  Q.h1 = a & good(f,'PSAL_ADJUSTED_QC',sz);
    a = good(f,'POSITION_QC',[n 1]) & good(f,'JULD_QC',[n 1]);  Q.pos = a;
    m = ncread(f,'DATA_MODE');  Q.mode = m(:);
    Q.prim = true(n,1);  Q.wmo = nan(n,1);
    try, c = ncread(f,'VERTICAL_SAMPLING_SCHEME');  if size(c,2) ~= n, c = c.'; end
        for i = 1:n, x = strtrim(c(:,i).');  x = x(x ~= char(0));  Q.prim(i) = isempty(x) || strncmpi(x,'Primary',7); end
    catch, end
    try, c = ncread(f,'PLATFORM_NUMBER');  if size(c,2) ~= n, c = c.'; end
        for i = 1:n, Q.wmo(i) = str2double(strtrim(c(:,i).')); end
    catch, end
end

function g = good(f,v,sz)
    c = ncread(f,v);  g = c == '1' | c == '2';  g = reshape(g,sz);
end

function [r,H] = compare(p,t,s,H,f,ix,iy,it,zh)
% T and S at 5 m and the isothermal layer depth, for Argo and HYCOM
    r = nan(1,6);  [p,o] = sort(p);  t = t(o);  s = s(o);  [p,o] = unique(p);  t = t(o);  s = s(o);
    if numel(p) < 5 || p(1) > 15, return; end
    T = interp1(p,t,5);  if ~isfinite(T) || T < 10 || T > 35, return; end
    if isempty(H)
        n = numel(zh);  a = double(ncread(f,'water_temp',[ix iy 1 it],[1 1 n 1]));  b = double(ncread(f,'salinity',[ix iy 1 it],[1 1 n 1]));
        H = [zh a(:) b(:)];  H = H(isfinite(a(:)) & isfinite(b(:)),:);
    end
    if size(H,1) < 5, return; end
    Th = interp1(H(:,1),H(:,2),5);  if ~isfinite(Th) || Th < 10 || Th > 35, return; end
    o = isfinite(s);  S = NaN;  if sum(o) > 1, S = interp1(p(o),s(o),5); end
    Sh = interp1(H(:,1),H(:,3),5);  if S < 25 || S > 40, S = NaN; end, if Sh < 25 || Sh > 40, Sh = NaN; end
    r = [T Th S Sh layer_depth(p,t) layer_depth(H(:,1),H(:,2))];
end

function d = layer_depth(z,T)
% depth where T is 0.2 C different from T at 5 m
    d = NaN;  if numel(z) < 3, return; end
    R = interp1(z,T,5);  if ~isfinite(R), return; end
    o = z >= 5;  z = z(o);  e = abs(T(o)-R);  k = find(e >= 0.2,1);
    if isempty(k), d = max(z); elseif k == 1, d = z(1); elseif e(k) == e(k-1), d = z(k);
    else, d = z(k-1)+(z(k)-z(k-1))*(0.2-e(k-1))/(e(k)-e(k-1)); end
end

function x = stats(A)
% n, bias, rmse, correlation (and median difference for salinity)
    x = [];
    for q = 1:3
        a = A(:,2*q-1);  b = A(:,2*q);  o = isfinite(a) & isfinite(b);  a = a(o);  e = b(o)-a;  r = NaN;
        if numel(a) > 2, c = corrcoef(a,b(o));  r = c(1,2); end
        x = [x numel(a) mean(e) sqrt(mean(e.^2)) r];
        if q == 2, x = [x median(e)]; end
    end
end

function d = dist_km(a,o,A,O)
    q = sind((A-a)/2).^2+cosd(a).*cosd(A).*sind((O-o)/2).^2;  d = 2*6371*asin(min(1,sqrt(q)));
end

function [fn,tm,ti] = hycom_times(p)
    d = dir(fullfile(p,'*.nc'));  fn = {};  tm = [];  ti = [];
    if isempty(d), error('no .nc files in %s',p); end
    for i = 1:numel(d)
        f = fullfile(p,d(i).name);
        try, v = double(ncread(f,'time'));  u = ncreadatt(f,'time','units'); catch, continue; end
        c = regexp(u,'hours since\s+(\d+)-(\d+)-(\d+)(?:[ T](\d+):(\d+))?','tokens','once');
        if isempty(c), fprintf('  %s left out, time in "%s"\n',d(i).name,u);  continue; end
        n = str2double(c);  n(~isfinite(n)) = 0;  n(end+1:5) = 0;
        v = datenum(n(1),n(2),n(3),n(4),n(5),0)+v(:)/24;
        tm = [tm; v];  ti = [ti; (1:numel(v)).'];  fn = [fn; repmat({f},numel(v),1)];
    end
    [tm,o] = sort(tm);  ti = ti(o);  fn = fn(o);
end
