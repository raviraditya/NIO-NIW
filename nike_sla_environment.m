% Sea level anomaly along the cyclone tracks (Figure S9, sea level rows of Table S2)
% at each track point: value at the centre and mean over a box of +/-150 km
% box mean > 0.05 m = anticyclonic, < -0.05 m = cyclonic

clc; clear; close all;

DATA_DIR = 'results';   % mat files from the main analysis
SLA_DIR  = 'data/SLA';     % cropped_ssha_2019.nc and so on
OUT_DIR  = 'results/SLA';
STORM = {'KYARR','AMPHAN','FANI','TAUKTAE'};  YEAR = [2019 2020 2019 2021];
NAME  = {'KYARR (AS)','AMPHAN (BoB)','FANI (BoB)','TAUKTAE (AS)'};
HALF  = 150/111;  LIM = 0.05;   % box half width (deg), limit (m)
if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end

fig = figure('Color','w','Units','centimeters','Position',[1 1 25 12]);
fprintf('\n%-9s%10s%10s%8s%8s%12s\n','','mean (m)','centre','anti %','cyc %','days off');
for s = 1:4
    T = load(fullfile(DATA_DIR,[STORM{s} '_V21.mat']),'lat_tc','lon_tc','time_tc');
    f = fullfile(SLA_DIR,sprintf('cropped_ssha_%d.nc',YEAR(s)));
    lon = double(ncread(f,'longitude'));  lat = double(ncread(f,'latitude'));  sla = double(ncread(f,'sla'));  [ts,unit] = file_time(f,YEAR(s));
    [lon,i] = sort(lon(:));  [lat,j] = sort(lat(:));  sla = sla(i,j,:);
    t = as_num(T.time_tc);  la = T.lat_tc(:);  lo = T.lon_tc(:);
    [c,b,off] = along(lon,lat,sla,ts,t,la,lo,HALF);
    if off > 1, error('%s: the sea-level file (%s) does not cover the track.',STORM{s},unit); end
    n = numel(t);  p = 100*[sum(b > LIM) sum(b < -LIM)]/n;
    fprintf('%-9s%+10.3f%+10.3f%8.1f%8.1f%12.2f\n',STORM{s},mn(b),mn(c),p,off);
    save(fullfile(OUT_DIR,[STORM{s} '_SLA.mat']),'t','la','lo','c','b','p','unit');

    m = 1.15*max(abs([b(isfinite(b)); c(isfinite(c))]));  x = t([1 end]);
    a = axes('Parent',fig,'Units','centimeters','Position',[1.7+(s-1)*5.9 6.9 4.9 4.2]);  hold(a,'on');
    fill(x([1 2 2 1]),[LIM; LIM; m; m],[1 0.90 0.90],'Parent',a,'EdgeColor','none');  fill(x([1 2 2 1]),[-m; -m; -LIM; -LIM],[0.90 0.90 1],'Parent',a,'EdgeColor','none');
    plot(a,x,[LIM LIM],'--','Color',[0.6 0 0]);  plot(a,x,[-LIM -LIM],'--','Color',[0 0 0.6]);  plot(a,x,[0 0],':','Color',0.4*[1 1 1]);
    plot(a,t,b,'k-','LineWidth',1.6);  title(a,NAME{s},'FontSize',10);  finish(a,x,m);  if s == 1, ylabel(a,'SLA, box mean (m)'); end
    a = axes('Parent',fig,'Units','centimeters','Position',[1.7+(s-1)*5.9 2.0 4.9 3.4]);  hold(a,'on');
    plot(a,x,[0 0],':','Color',0.4*[1 1 1]);  plot(a,t,c,'b-','LineWidth',1.4);  plot(a,t,b,'r-','LineWidth',1.6);  finish(a,x,m);
    title(a,sprintf('anti %.0f%% / cyc %.0f%%',p),'FontSize',9,'FontWeight','normal');  xlabel(a,'Date (UTC)');
    if s == 1, ylabel(a,'SLA (m)'); end
end
axes('Parent',fig,'Units','centimeters','Position',[0 0 25 12],'Visible','off','XLim',[0 25],'YLim',[0 12]);  hold on;
plot([7.2 8.4],[0.35 0.35],'b-','LineWidth',1.4);  text(8.6,0.35,'at centre','FontSize',9);  plot([12.2 13.4],[0.35 0.35],'r-','LineWidth',1.6);  text(13.6,0.35,'box mean (R = 150 km)','FontSize',9);
text(0.2,11.5,'(a)','FontSize',12,'FontWeight','bold');  text(0.2,6.1,'(b)','FontSize',12,'FontWeight','bold');
set(fig,'PaperPositionMode','auto');  print(fig,fullfile(OUT_DIR,'FigS9_SLA_Environment.png'),'-dpng','-r400');
fprintf('\nFigure and files are in %s\n',OUT_DIR);

%% functions
function [c,b,off] = along(lon,lat,sla,ts,t,la,lo,w)
% sla at the centre and box mean, off = how far the nearest daily field is in time
    n = numel(t);  c = nan(n,1);  b = c;  off = 0;
    for i = 1:n
        [d,k] = min(abs(ts-t(i)));  off = max(off,d);  F = sla(:,:,k).';
        c(i) = interp2(lon,lat,F,lo(i),la(i));
        v = F(abs(lat-la(i)) <= w,abs(lon-lo(i)) <= w);  b(i) = mn(v(:));
    end
end

function finish(a,x,m)
    d = ceil(x(1)):floor(x(2));  d = d(1:ceil(numel(d)/4):end);  d = d(d < x(2)-0.05*(x(2)-x(1)));
    set(a,'XLim',x,'YLim',[-m m],'XTick',d,'XTickLabel',cellstr(datestr(d(:),'dd mmm')),'FontSize',9,'Box','on','Layer','top');
end

function m = mn(x), x = x(isfinite(x));  m = NaN;  if ~isempty(x), m = mean(x); end, end

function t = as_num(t)
    if isa(t,'datetime'), t = datenum(t); end
    t = double(t(:));
end

function [t,u] = file_time(f,yr)
% dates from the unit in the file, if there is no unit try 1 Jan of the year and 1950
    v = double(ncread(f,'time'));  u = '';  try, u = ncreadatt(f,'time','units'); catch, end
    if isempty(u)
        for d0 = [datenum(yr,1,1) datenum(1950,1,1)]
            t = d0+v(:);  if min(t) >= datenum(yr,1,1)-1 && max(t) <= datenum(yr,12,31)+2, u = ['no unit in the file, taken as days since ' datestr(d0,'yyyy-mm-dd')];  return; end
        end
        error('no time unit in %s, first value %g, last value %g',f,v(1),v(end));
    end
    c = regexp(u,'^\s*(\w+)\s+since\s+(\d+)-(\d+)-(\d+)(?:[ T](\d+):(\d+))?','tokens','once');
    if isempty(c), error('time unit "%s" not understood in %s',u,f); end
    n = str2double(c(2:end));  n(~isfinite(n)) = 0;  n(end+1:5) = 0;  k = 1;
    if strncmpi(c{1},'hour',4), k = 1/24; elseif strncmpi(c{1},'sec',3), k = 1/86400; elseif strncmpi(c{1},'min',3), k = 1/1440; end
    t = datenum(n(1),n(2),n(3),n(4),n(5),0)+k*v(:);
end
