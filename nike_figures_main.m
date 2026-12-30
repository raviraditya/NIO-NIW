% Figures of the main paper
% reads the saved mat files only, so it is quick
% if a file for one figure is missing it says so and goes on with the next one
% extra files: figure 1 (tracks, gebco), 3 (RMAX_WDR.mat), 5 (*_vertprop.mat),
% 6 (ROTARY_CELLS.mat), amplitude ratio (STATION_SWEEP_V21.mat), mooring (Fig_Q12_Mooring.png)
% the values in the figures are saved in Main_Figures_QC.txt

clc; clear; close all;

DATA_DIR   = 'results';
TRACK_DIR  = 'data/IMD';
BATHY_FILE = 'data/gebco_2025.nc';
MOOR_FIG   = 'results/Fig_Q12_Mooring.png';
OUT_DIR    = fullfile(DATA_DIR,'MAIN_FIGURES');
DRAW       = 1:10;     % e.g. [2 5] for only figures 2 and 5

G = settings(DATA_DIR,OUT_DIR);
G.track = TRACK_DIR;  G.bathy = BATHY_FILE;  G.moor = MOOR_FIG;
if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end

D = load_storms(G);
JOB = {@figure01,@figure02,@figure03,@figure04,@figure05,@figure06,@figure07,@figure_station,@figure_ratio,@figure_mooring};
ok = true(1,10);
for k = DRAW
    try
        JOB{k}(G,D);
    catch err
        ok(k) = false;
        fprintf('\n  FIGURE %d NOT DRAWN: %s\n',k,err.message);
        if ~isempty(err.stack), fprintf('      in %s, line %d\n',err.stack(1).name,err.stack(1).line); end
    end
end
if ~isempty(DRAW), fprintf('\n%d of %d figures are in %s\n',sum(ok(DRAW)),numel(DRAW),OUT_DIR); end
write_values(G,D,fullfile(OUT_DIR,'Main_Figures_QC.txt'));
if ~all(ok(DRAW)), fprintf('Figure(s) %s failed.\n',num2str(DRAW(~ok(DRAW)))); end

%% FIGURE 1: tracks and region
function figure01(G,~)
    LON = [50 95];  LAT = [2 28];  STRIDE = 4;  R_NI = 150;
    CSV = {'Kyarr.csv','Amphan.csv','Fani_v2.csv','Tauktae.csv'};
    VMAX = [130 130 115 100];  NPT = [77 45 65 40];   % max wind (kt) and number of points, just to check the track files
    T = cell(1,4);
    for i = 1:4
        [T{i}.t,T{i}.lat,T{i}.lon,T{i}.v,T{i}.u] = read_track(fullfile(G.track,CSV{i}));
        if abs(max(T{i}.v)-VMAX(i)) > 5, error('%s: largest wind %.0f kt, %d expected. Wrong track file.',CSV{i},max(T{i}.v),VMAX(i)); end
        if numel(T{i}.t) ~= NPT(i), fprintf('  %s has %d points, Table 1 gives %d\n',CSV{i},numel(T{i}.t),NPT(i)); end
        if any(T{i}.lon < LON(1) | T{i}.lon > LON(2) | T{i}.lat < LAT(1) | T{i}.lat > LAT(2)), fprintf('  %s leaves the map\n',CSV{i}); end
    end
    x = double(ncread(G.bathy,'lon'));  y = double(ncread(G.bathy,'lat'));
    ix = find(x >= LON(1) & x <= LON(2));  iy = find(y >= LAT(1) & y <= LAT(2));
    n = [floor((numel(ix)-1)/STRIDE)+1, floor((numel(iy)-1)/STRIDE)+1];
    e = double(ncread(G.bathy,'elevation',[ix(1) iy(1)],n,[STRIDE STRIDE])).';
    x = x(ix(1)+(0:n(1)-1)*STRIDE);  y = y(iy(1)+(0:n(2)-1)*STRIDE);

    W = 18.3;  xl = 1.35;  mw = 15.2;  mh = mw*diff(LAT)/(diff(LON)*cosd(mean(LAT)));  H = mh+6.8;
    fig = new_figure(W,H);
    ax = place(fig,xl,H-0.5-mh,mw,mh);
    anc = [210 237 250; 168 217 242; 122 186 230; 79 148 209; 48 110 176; 23 64 122]/255;
    cm = interp1(linspace(0,1,6),anc,linspace(0,1,256));
    q = sqrt(max(-e,0)/5000);  rgb = to_rgb(q,cm,[0 1],[]);
    land = e >= 0;  lc = [235 230 214]/255;
    for c = 1:3, b = rgb(:,:,c);  b(land) = lc(c);  rgb(:,:,c) = b; end
    image(ax,x([1 end]),y([1 end]),rgb);  hold(ax,'on');  set(ax,'YDir','normal');
    es = conv2(e([1 1 1:end end end],[1 1 1:end end end]),ones(5)/25,'valid');   % smooth it a bit for the contour lines
    contour(ax,x,y,-es,[200 200],'LineColor',0.35*[1 1 1],'LineWidth',0.4);
    contour(ax,x,y,-es,[1000 1000],'LineColor',0.20*[1 1 1],'LineWidth',0.5);
    contour(ax,x,y,-es,[3000 3000],'LineColor',0.92*[1 1 1],'LineWidth',0.5);
    contour(ax,x,y,e,[0 0],'LineColor',[0.15 0.15 0.15],'LineWidth',0.6);
    for i = 1:4
        c = G.tc(i,:);  plot(ax,T{i}.lon,T{i}.lat,'-','Color',c,'LineWidth',1.5);
        for k = 1:numel(T{i}.t)
            plot(ax,T{i}.lon(k),T{i}.lat(k),'o','MarkerSize',msize(T{i}.v(k)),'MarkerFaceColor',c,'MarkerEdgeColor',[0.1 0.1 0.1],'LineWidth',0.3);
        end
        [~,k] = max(T{i}.v);  a = linspace(0,2*pi,120);  r = R_NI/111.2;
        cx = T{i}.lon(k)+r*cos(a)/cosd(T{i}.lat(k));  cy = T{i}.lat(k)+r*sin(a);
        plot(ax,cx,cy,'-','Color','w','LineWidth',2.2);  plot(ax,cx,cy,'-','Color',c*0.75,'LineWidth',1.1);
    end
    set(ax,'XLim',LON,'YLim',LAT,'XTick',50:5:95,'YTick',5:5:25);  dress(ax);  set(ax,'Box','on');
    xlabel(ax,['Longitude (' char(176) 'E)']);  ylabel(ax,['Latitude (' char(176) 'N)']);
    names = {'Arabian Sea',65.5,10.5,'w'; {'Bay of','Bengal'},90.7,17.6,'w'; 'India',78.5,21.5,[0.35 0.3 0.2]};
    for k = 1:3
        text(names{k,2},names{k,3},names{k,1},'Parent',ax,'FontSize',9,'FontAngle','italic','FontWeight','bold', ...
            'Color',names{k,4},'HorizontalAlignment','center');
    end
    letter(ax,'a',-1.2,0.02);
    dt = [0 200 1000 2000 3000 4000 5000];
    colour_bar(fig,[xl+mw+0.2 H-0.5-mh 0.28 mh],cm,sqrt(dt/5000),compose_int(dt),'Depth (m)',true,G);

    gx = 0.45;  pw = (W-xl-1.2-3*gx)/4;  ph = 2.55;  y0 = 2.05;
    for i = 1:4
        t = T{i}.t;  c = G.tc(i,:);  x0 = xl+(i-1)*(pw+gx);
        ax = place(fig,x0,y0,pw,ph);  hold(ax,'on');
        plot(ax,t,T{i}.v,'-','Color',c,'LineWidth',1.6);
        set(ax,'YLim',[0 150],'YTick',0:50:150);  date_axis(ax,t,G.step(i),true,G.cal{i});  dress(ax);
        if i == 1, ylabel(ax,'V_{max} (kt)'); else, set(ax,'YTickLabel',[]); end
        head(ax,G.name{i},0.12);  letter(ax,char('a'+i),-1.2*(i == 1)-0.05*(i > 1),0.10);
        b = place(fig,x0,y0,pw,ph);  plot(b,t,T{i}.u,'--','Color',0.35*[1 1 1],'LineWidth',0.9);
        set(b,'Color','none','YAxisLocation','right','XTick',[],'XLim',get(ax,'XLim'),'YLim',[0 15],'YTick',0:5:15,'YColor',0.35*[1 1 1]);  dress(b);
        if i == 4, ylabel(b,'U_h (m s^{-1})'); else, set(b,'YTickLabel',[]); end
    end
    key = {};
    for i = 1:4, key(end+1,:) = {'mline',G.tc(i,:),'-',1.5,'o',G.name{i}}; end
    key(end+1,:) = {'marker',[1 1 1],'',msize(50),'o','50 kt'};
    key(end+1,:) = {'marker',[1 1 1],'',msize(120),'o','120 kt'};
    key(end+1,:) = {'ring',0.4*[1 1 1],'',9,'o','150 km disk at peak V_{max}'};
    key(end+1,:) = {'line',0.35*[1 1 1],'--',0.9,'','Translation speed U_h'};
    key_strip(fig,0.12,key,4,G);
    finish(fig,G,'Fig01_Tracks_Region.png');
end

function m = msize(v)
    v(~isfinite(v)) = 30;  m = 2.2+4.0*max(v-20,0)/120;
end

function [t,la,lo,v,u] = read_track(f)
    if ~exist(f,'file'), error('missing %s',f); end
    A = readtable(f);  n = A.Properties.VariableNames;
    t = datenum(A.year,A.month,A.day,A.hour,0,0);  la = A.lat;  lo = A.lon;
    if any(strcmp(n,'vmax')), v = A.vmax; else, v = A.Vmax; end
    u = nan(size(t));  if any(strcmp(n,'Speed')), u = A.Speed*0.514444; end
end

%% FIGURE 2: forcing and wind work
function figure02(G,D)
    [fig,C] = grid_figure(18.3,[2.75 2.75 2.75],1.5);
    IN = [27 127 122]/255;  OUTC = [217 115 13]/255;
    fprintf('\nFigure 2   mean and peak stress, mean power, signed and positive work\n');
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;
        y = S.WindStress_Nm2(:);  ax = cell_axes(fig,C,1,j);
        area_line(ax,t,y,G.BL,0.25);  set(ax,'YLim',[0 1.08*max(y)]);
        head(ax,G.name{j},0.55);  note(ax,sprintf('mean %.2f, peak %.2f',nmean(y),max(y)));
        p = S.WindPower_NI_Wm2(:);  ax = cell_axes(fig,C,2,j);  hold(ax,'on');
        fill_sign(ax,t,p,IN,OUTC);
        plot(ax,t,p,'k-','LineWidth',0.9);  plot(ax,t([1 end]),[0 0],'k-','LineWidth',0.5);
        set(ax,'YLim',padded(p,0.08));  note(ax,sprintf('mean %+.3f',nmean(p)));
        a = S.WindWork_pos_Jm2(:)/1e3;  b = S.WindWork_signed_Jm2(:)/1e3;  ax = cell_axes(fig,C,3,j);  hold(ax,'on');
        plot(ax,t([1 end]),[0 0],'-','Color',0.5*[1 1 1],'LineWidth',0.5);
        plot(ax,t,a,'-','Color',G.PU,'LineWidth',1.5);  plot(ax,t,b,'--','Color',[201 138 27]/255,'LineWidth',1.5);
        set(ax,'YLim',padded([a;b],0.06));  note(ax,sprintf('%+.1f and %.1f',last_of(b),last_of(a)));
        fprintf('  %-8s %.3f %.3f  %+.4f  %+.1f %.1f\n',G.storm{j},nmean(y),max(y),nmean(p),last_of(b),last_of(a));
        for i = 1:3, date_axis(C.ax(i,j,fig),t,G.step(j),i == 3,G.cal{j}); end
    end
    row_labels(fig,C,{'Stress (N m^{-2})','Power (W m^{-2})','Work (kJ m^{-2})'});
    key_strip(fig,0.12,{'patch',IN,'',0.5,'','Into the ocean'; 'patch',OUTC,'',0.5,'','Out of the ocean'; ...
        'line',G.PU,'-',1.5,'','Positive steps only'; 'line',[201 138 27]/255,'--',1.5,'','Signed'},4,G);
    finish(fig,G,'Fig02_Storm_Forcing.png');
end

%% FIGURE 3: energy, resonance, phase
function figure03(G,D)
    [fig,C] = grid_figure(18.3,[2.75 2.75 2.75],1.5);
    f = find_file(G,'RMAX_WDR.mat');  R = load(f);
    fprintf('\nFigure 3   peak windowed and coherent energy, median S, median phase, aligned %%\n');
    SUP = [251 234 230]/255;  RES = [207 232 207]/255;  SUB = [220 233 248]/255;
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;
        w = S.NIKE_broadband_Jm2(:)/1e3;  c = S.NIKE_coherent_Jm2(:)/1e3;  ax = cell_axes(fig,C,1,j);
        area_line(ax,t,w,G.BL,0.20);  area_line(ax,t,c,G.OR,0.35);  set(ax,'YLim',[0 1.08*max(w)]);
        head(ax,G.name{j},0.55);  note(ax,sprintf('peak %.1f and %.1f',max(w),max(c)));
        y = double(R.OUT.(G.storm{j}).S(:));  ax = cell_axes(fig,C,2,j);  hold(ax,'on');
        if numel(y) ~= numel(t), error('S has %d values, the track %d',numel(y),numel(t)); end
        band(ax,t,[0.5 0.7],SUB);  band(ax,t,[0.7 1.3],RES);  band(ax,t,[1.3 12],SUP);
        plot(ax,t,y,'-','Color',G.PU,'LineWidth',1.3);
        set(ax,'YScale','log','YLim',[0.5 12],'YTick',[0.5 1 2 5 10],'YTickLabel',{'0.5','1','2','5','10'},'YMinorTick','off');
        note(ax,sprintf('median %.2f',nmedian(y)));
        p = S.phase_tau_uI_deg(:);  o = isfinite(p);  al = 100*mean(abs(p(o)) < 45);
        ax = cell_axes(fig,C,3,j);  hold(ax,'on');  band(ax,t,[-45 45],RES);
        plot(ax,t([1 end]),[0 0],'k-','LineWidth',0.5);
        tt = t(:);  pp = p;   % break the line where it jumps at 180
        for k = numel(p)-1:-1:1
            if abs(p(k+1)-p(k)) > 180, tt = [tt(1:k); tt(k); tt(k+1:end)];  pp = [pp(1:k); NaN; pp(k+1:end)]; end
        end
        plot(ax,tt,pp,'-','Color',G.PU,'LineWidth',1.0);
        plot(ax,t,p,'o','MarkerSize',1.8,'MarkerFaceColor',G.PU,'MarkerEdgeColor',G.PU);
        set(ax,'YLim',[-190 190],'YTick',-180:90:180);
        note(ax,sprintf('median %.0f%s, aligned %.0f%%',nmedian(p),char(176),al));
        fprintf('  %-8s %.2f %.2f  %.2f  %.1f  %.1f\n',G.storm{j},max(w),max(c),nmedian(y),nmedian(p),al);
        for i = 1:3, date_axis(C.ax(i,j,fig),t,G.step(j),i == 3,G.cal{j}); end
    end
    row_labels(fig,C,{'Energy (kJ m^{-2})','Resonance {\itS}','\Delta\phi (degrees)'});
    key_strip(fig,0.12,{'line',G.BL,'-',1.3,'','Windowed kinetic energy'; 'line',G.OR,'-',1.3,'','Coherent NIKE'; ...
        'patch',SUP,'',1,'','Super-resonant'; 'patch',RES,'',1,'','Resonant (b), aligned (c)'; 'patch',SUB,'',1,'','Sub-resonant'},5,G);
    finish(fig,G,'Fig03_NIKE_S_Phase.png');
end

%% FIGURE 4: depth-time structure
function figure04(G,D)
    [fig,C] = grid_figure(18.3,[2.85 2.85 2.85],1.5,1.75);
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;  bad = ~isfinite(S.NIKE_broadband_z_save);
        A = {S.NIKE_coherent_z_save,S.NIKE_broadband_z_save,S.NIKE_coherent_z_save./S.NIKE_broadband_z_save};
        lim = {[0.1 300],[0.3 600],[0 1]};  cm = {G.inferno,G.inferno,G.viridis};
        ce = S.NIKE_centroid_m(:);  ce(~(S.NIKE_coherent_Jm2(:) > 0)) = NaN;
        for i = 1:3
            ax = cell_axes(fig,C,i,j);
            depth_time(ax,t,S.z,A{i},bad,lim{i},i < 3,cm{i},400);
            white_line(ax,t,S.MLD_m(:));
            if i == 1, plot(ax,t(isfinite(ce)),ce(isfinite(ce)),'--','Color',[127 227 255]/255,'LineWidth',1.2);  head(ax,G.name{j},0.12); end
            date_axis(ax,t,G.step(j),i == 3,G.cal{j});
            if j > 1, set(ax,'YTickLabel',[]); end
        end
    end
    row_labels(fig,C,{'Depth (m)','Depth (m)','Depth (m)'});
    xb = 18.3-1.6;
    tk = [0.1 1 10 100];  colour_bar(fig,[xb C.y(1) 0.28 C.h(1)],G.inferno,log10(tk/0.1)/log10(3000),{'0.1','1','10','100'},'Coherent (J m^{-3})',false,G);
    tk = [1 10 100];      colour_bar(fig,[xb C.y(2) 0.28 C.h(2)],G.inferno,log10(tk/0.3)/log10(2000),{'1','10','100'},'Windowed (J m^{-3})',false,G);
    colour_bar(fig,[xb C.y(3) 0.28 C.h(3)],G.viridis,0:0.25:1,{'0','0.25','0.5','0.75','1'},'Fraction {\itR_C}',false,G);
    key_strip(fig,0.12,{'wline',[1 1 1],'-',1.6,'','Mixed-layer depth'; 'wline',[127 227 255]/255,'--',1.3,'','Energy-weighted mean depth (a)'; ...
        'patch',G.nodata,'',1,'','No data'},3,G);
    finish(fig,G,'Fig04_Vertical_NIKE.png');
end

%% FIGURE 5: vertical propagation
function figure05(G,D)
    W = 18.3;  H = 13.5;  fig = new_figure(W,H);  hc = [3.0 3.0 2.7];  yc = [H-0.75-3.0, H-0.75-3.0-1.65-3.0, 0.65];
    C = col_layout(W,yc,hc,1.75);
    fprintf('\nFigure 5   wavelength (m), share below 200 m band-passed and fit (%%)\n');
    fr = zeros(4,2);
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;
        ax = cell_axes(fig,C,1,j);
        depth_time(ax,t,S.z,S.NIKE_coherent_z_save,~isfinite(S.NIKE_broadband_z_save),[0.1 300],true,G.inferno,400);
        white_line(ax,t,S.MLD_m(:));
        plot(ax,t([1 end]),[200 200],'--','Color',[127 227 255]/255,'LineWidth',1.1);
        head(ax,G.name{j},0.12);  date_axis(ax,t,G.step(j),true,G.cal{j});
        V = load(find_file(G,[G.storm{j} '_vertprop.mat']));
        z = double(V.z(:));  ph = double(V.phase);  if size(ph,2) ~= numel(z), ph = ph.'; end
        k = z <= 200;  z = z(k);  ph = ph(:,k);
        zi = 0.5:1:199.5;  ed = [-1; 0.5*(z(1:end-1)+z(2:end)); 1e4];  id = zeros(size(zi));
        for q = 1:numel(zi), id(q) = find(ed <= zi(q),1,'last'); end
        ax = cell_axes(fig,C,2,j);  dd = (0:size(ph,1)-1)/8;
        image(ax,dd([1 end]),zi([1 end]),to_rgb(ph(:,id).',G.cyclic,[-pi pi],G.nodata));  hold(ax,'on');
        set(ax,'YDir','reverse','YLim',[0 200],'YTick',0:50:200,'XLim',dd([1 end]),'XTick',0:2:10);  dress(ax);
        xlabel(ax,'Day of record');
        lam = 2*pi/abs(nmedian(double(V.mslopes(:))));
        if j < 4, note(ax,sprintf('{\\it\\lambda_z} = %.0f m',lam));
        else
            note(ax,'{\it\lambda_z} not resolved');
            text(5,135,'no water below 70 m','Parent',ax,'FontSize',7,'HorizontalAlignment','center');
        end
        if j > 1, set(C.ax(1,j,fig),'YTickLabel',[]);  set(ax,'YTickLabel',[]); end
        fr(j,:) = [share(S.NIKE_band_z_save,S.z,200) share(S.NIKE_coherent_z_save,S.z,200)];
        fprintf('  %-8s %.0f   %.1f %.1f\n',G.storm{j},lam,fr(j,:));
    end
    xb = W-1.6;  tk = [0.1 1 10 100];
    colour_bar(fig,[xb C.y(1) 0.28 C.h(1)],G.inferno,log10(tk/0.1)/log10(3000),{'0.1','1','10','100'},'Coherent (J m^{-3})',false,G);
    colour_bar(fig,[xb C.y(2) 0.28 C.h(2)],G.cyclic,[0 0.5 1],{'-\pi','0','\pi'},'Phase',false,G);
    ax = place(fig,C.x(1),yc(3),C.x(4)+C.w-C.x(1),hc(3));  hold(ax,'on');  LB = [157 195 230]/255;
    for j = 1:4
        bar_at(ax,j-0.18,fr(j,1),0.33,G.BL);  bar_at(ax,j+0.18,fr(j,2),0.33,LB);
        text(j-0.18,fr(j,1)+0.3,sprintf('%.1f',fr(j,1)),'Parent',ax,'FontSize',7.5,'HorizontalAlignment','center','VerticalAlignment','bottom');
        text(j+0.18,fr(j,2)+0.3,sprintf('%.1f',fr(j,2)),'Parent',ax,'FontSize',7.5,'HorizontalAlignment','center','VerticalAlignment','bottom');
    end
    set(ax,'XLim',[0.5 4.5],'XTick',1:4,'XTickLabel',G.name,'YLim',[0 15],'YTick',0:5:15);  dress(ax);
    ylabel(ax,'Below 200 m (%)');  letter(ax,'c',-1.05,0.10);
    bar_at(ax,3.52,13.2,0.14,G.BL,11.9);   text(3.63,12.55,'Band-passed','Parent',ax,'FontSize',7.5);
    bar_at(ax,3.52,11.0,0.14,LB,9.7);      text(3.63,10.35,'Coherent (fit at {\itf})','Parent',ax,'FontSize',7.5);
    row_labels(fig,C,{'Depth (m)','Depth (m)'});
    finish(fig,G,'Fig05_Vertical_Propagation.png');
end

%% FIGURE 6: partition and rotary spectra
function figure06(G,D)
    W = 18.3;  H = 11.6;  fig = new_figure(W,H);  hc = [3.3 3.3];  yc = [H-1.2-3.3, 2.35];  C = col_layout(W,yc,hc,0.25);
    Q = load(find_file(G,'ROTARY_CELLS.mat'));  nu = double(Q.NU(:));
    ML = [141 187 227]/255;  BE = [230 150 72]/255;  w = nu >= 0.5 & nu <= 2;
    fprintf('\nFigure 6   below the mixed layer band-passed and fit (%%), peaks, clockwise peak / f, rotary coefficient\n');
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;
        q = split_ml(S.NIKE_band_z_save,S.z,S.MLD_m)/1e3;  f = split_ml(S.NIKE_coherent_z_save,S.z,S.MLD_m)/1e3;
        ax = cell_axes(fig,C,1,j);  hold(ax,'on');  o = isfinite(sum(q,2));  tt = t(o);  a = q(o,2);  b = sum(q(o,:),2);
        if any(~o & isfinite(S.NIKE_coherent_Jm2(:))), fprintf('  %s: %d step(s) without a mixed-layer depth, joined by a line\n',G.storm{j},sum(~o & isfinite(S.NIKE_coherent_Jm2(:)))); end
        fill([tt; flipud(tt)],[zeros(size(a)); flipud(a)],BE,'Parent',ax,'EdgeColor','none');
        fill([tt; flipud(tt)],[a; flipud(b)],ML,'Parent',ax,'EdgeColor','none');
        plot(ax,tt,b,'k-','LineWidth',1.1);  c = sum(f,2);  oc = isfinite(c);  plot(ax,t(oc),c(oc),'k:','LineWidth',1.3);
        set(ax,'YLim',[0 1.08*max([b;c(oc)])]);  head(ax,G.name{j},0.55);
        note(ax,sprintf('below ML %.1f%% (fit %.1f%%)',below(q),below(f)));  date_axis(ax,t,G.step(j),true,G.cal{j});
        R = Q.R.(G.storm{j});  ax = cell_axes(fig,C,2,j);  hold(ax,'on');  cw = pick(R.CWA,nu);  yl = [3e-5 0.7];
        fill([0.7 1.5 1.5 0.7],yl([1 1 2 2]),0.93*[1 1 1],'Parent',ax,'EdgeColor','none');
        plot(ax,[1 1],yl,'k-','LineWidth',0.6);
        plot(ax,nu,pick(R.CWB,nu),':','Color',0.45*[1 1 1],'LineWidth',1.1);
        plot(ax,nu,pick(R.CCA,nu),'--','Color',G.OR,'LineWidth',1.2);  plot(ax,nu,cw,'-','Color',G.BL,'LineWidth',1.6);
        set(ax,'YScale','log','YLim',yl,'YTick',[1e-4 1e-3 1e-2 1e-1],'XLim',[0.1 3],'XTick',1:3,'YMinorTick','off');  dress(ax);
        xlabel(ax,'Frequency / local {\itf}');  nw = nu(w);  [~,k] = max(cw(w));
        note(ax,sprintf('peak %.2f{\\itf}, coefficient %.2f',nw(k),double(R.RCA(1))));
        if j > 1, set(ax,'YTickLabel',[]); end
        fprintf('  %-8s %.1f %.1f   %.2f %.2f   %.2f %.2f\n',G.storm{j},below(q),below(f),max(b),max(c(oc)),nw(k),double(R.RCA(1)));
    end
    row_labels(fig,C,{'NIKE (kJ m^{-2})','Rotary power (m^2 s^{-2})'});
    key_strip(fig,0.12,{'patch',ML,'',1,'','Within the mixed layer'; 'patch',BE,'',1,'','Below the mixed layer'; ...
        'line',[0 0 0],'-',1.1,'','Total, band-passed'; 'line',[0 0 0],':',1.3,'','Total, coherent'; ...
        'line',G.BL,'-',1.6,'','Clockwise, after the TC'; 'line',G.OR,'--',1.2,'','Counter-clockwise, after'; ...
        'line',0.45*[1 1 1],':',1.1,'','Clockwise, before the TC'; 'patch',0.93*[1 1 1],'',1,'','0.7{\itf} to 1.5{\itf}'},4,G);
    finish(fig,G,'Fig06_Partition_Rotary.png');
end

%% FIGURE 7: right and left
function figure07(G,D)
    W = 18.3;  h = [2.7 2.7 2.5 2.7];  gap = [0.75 1.55 0.95];  H = 1.2+sum(h)+sum(gap)+1.75;
    y = zeros(1,4);  y(1) = H-1.2-h(1);  for i = 2:4, y(i) = y(i-1)-gap(i-1)-h(i); end
    fig = new_figure(W,H);  C = col_layout(W,y,h,0.25);
    RC = [194 59 34]/255;  LC = G.BL;  WR = [251 234 230]/255;  WL = [220 233 248]/255;
    fprintf('\nFigure 7   right/left of means, median ratio, below the mixed layer, stress\n');
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;
        R = S.NIKE_coherent_right_Jm2(:)/1e3;  L = S.NIKE_coherent_left_Jm2(:)/1e3;
        ax = cell_axes(fig,C,1,j);  area_line(ax,t,R,RC,0.22);  area_line(ax,t,L,LC,0.22);  set(ax,'YLim',[0 1.08*max([R;L])]);
        head(ax,G.name{j},0.55);  note(ax,sprintf('mean right/left %.2f',nmean(R)/nmean(L)));
        q = S.Asymmetry_Ratio(:);  ax = cell_axes(fig,C,2,j);  hold(ax,'on');
        band(ax,t,[1.5 12],WR);  band(ax,t,[0.25 0.67],WL);  plot(ax,t([1 end]),[1 1],'k-','LineWidth',0.6);
        plot(ax,t,q,'-','Color',G.PU,'LineWidth',1.3);
        set(ax,'YScale','log','YLim',[0.25 12],'YTick',[0.5 1 2 5 10],'YTickLabel',{'0.5','1','2','5','10'},'YMinorTick','off');
        note(ax,sprintf('median %.2f',nmedian(q)));
        r = split_ml(S.NIKE_coherent_z_right,S.z,S.MLD_m)/1e3;  l = split_ml(S.NIKE_coherent_z_left,S.z,S.MLD_m)/1e3;
        g = sum(r,2) > 0 & sum(l,2) > 0;  r = r(g,2);  l = l(g,2);  ax = cell_axes(fig,C,3,j);  hold(ax,'on');
        bar_at(ax,1,mean(r),0.55,RC+0.25*(1-RC));  bar_at(ax,2,mean(l),0.55,LC+0.25*(1-LC));
        whisker(ax,1,mean(r),std(r));  whisker(ax,2,mean(l),std(l));
        set(ax,'XLim',[0.4 2.6],'XTick',[1 2],'XTickLabel',{'Right','Left'},'YLim',[0 1.08*max(mean(r)+std(r),mean(l)+std(l))]);  dress(ax);
        note(ax,sprintf('right/left %.2f',mean(r)/mean(l)));
        a = S.WindStress_right_Nm2(:);  b = S.WindStress_left_Nm2(:);  ax = cell_axes(fig,C,4,j);
        area_line(ax,t,a,RC,0.22);  area_line(ax,t,b,LC,0.22);  set(ax,'YLim',[0 1.08*max([a;b])]);
        note(ax,sprintf('right/left %.2f',nmean(a)/nmean(b)));
        fprintf('  %-8s %.2f %.2f %.2f %.2f   (%d steps in c)\n',G.storm{j},nmean(R)/nmean(L),nmedian(q),mean(r)/mean(l),nmean(a)/nmean(b),sum(g));
        date_axis(C.ax(1,j,fig),t,G.step(j),false,'');  date_axis(C.ax(2,j,fig),t,G.step(j),true,G.cal{j});  date_axis(ax,t,G.step(j),true,G.cal{j});
    end
    row_labels(fig,C,{'NIKE (kJ m^{-2})','Right / left','Below ML (kJ m^{-2})','Stress (N m^{-2})'});
    key_strip(fig,0.12,{'line',RC,'-',1.5,'','Right of the track'; 'line',LC,'-',1.5,'','Left of the track'; ...
        'patch',WR,'',1,'','Right-biased (above 1.5)'; 'patch',WL,'',1,'','Left-biased (below 0.67)'},4,G);
    finish(fig,G,'Fig07_RightLeft_Asymmetry.png');
end

%% fixed stations
function figure_station(G,D)
    W = 18.3;  H = 10.6;  fig = new_figure(W,H);  hc = [3.4 3.3];  yc = [H-0.75-3.4, 1.95];  C = col_layout(W,yc,hc,1.75);
    RC = [194 59 34]/255;
    fprintf('\nStation figure   day of the column maximum, of the maximum below 200 m, lag, column at the end / maximum\n');
    for j = 1:4
        S = D.(G.storm{j});  t = S.tw;  M = S.MLD_wake(:);
        ax = cell_axes(fig,C,1,j);
        depth_time(ax,t,S.z,S.NIKE_band_z_wake,~isfinite(S.NIKE_band_z_wake),[1 300],true,G.inferno,400);
        white_line(ax,t,M);  plot(ax,t([1 end]),[200 200],'--','Color',[127 227 255]/255,'LineWidth',1.1);
        head(ax,G.name{j},0.12);  date_axis(ax,t,3,false,'');
        c = S.NIKE_band_Jm2_wake(:);  d = S.NIKE_band_below200_Jm2_wake(:);  [mc,ic] = max(c);  [md,id] = max(d);
        cut = numel(t)-id <= 5;  lag = t(id)-t(ic);
        bx = place(fig,C.x(j),C.y(2),C.w,C.h(2));  plot(bx,t(isfinite(M)),M(isfinite(M)),'-','Color',0.62*[1 1 1],'LineWidth',1.0);   % mixed layer, right axis
        set(bx,'YAxisLocation','right','YDir','reverse','YLim',[10 60],'YTick',20:20:60,'XTick',[],'XLim',t([1 end]),'YColor',0.4*[1 1 1]);  dress(bx);
        if j < 4, set(bx,'YTickLabel',[]); else, ylabel(bx,'Mixed-layer depth (m)'); end
        ax = cell_axes(fig,C,2,j);  hold(ax,'on');  set(ax,'Color','none');
        plot(ax,t,c/mc,'-','Color',G.BL,'LineWidth',1.6);  plot(ax,t,d/md,'--','Color',RC,'LineWidth',1.6);
        plot(ax,t(ic),1,'o','MarkerSize',4.5,'MarkerFaceColor',G.BL,'MarkerEdgeColor',G.BL);
        plot(ax,t(id),1,'s','MarkerSize',4.5,'MarkerFaceColor',RC,'MarkerEdgeColor',RC);
        set(ax,'YLim',[0 1.1],'YTick',0:0.25:1);  date_axis(ax,t,3,true,G.cal{j});
        ge = '';  if cut, ge = '\geq '; end
        note(ax,sprintf('lag %s%.1f d',ge,lag));
        if j > 1, set(ax,'YTickLabel',[]);  set(C.ax(1,j,fig),'YTickLabel',[]); end
        fprintf('  %-8s %.2f %.2f  %.2f%s  %.2f\n',G.storm{j},t(ic)-t(1),t(id)-t(1),lag,char(43*cut+32*~cut),c(end)/mc);
    end
    tk = [1 10 100];
    colour_bar(fig,[W-1.6 C.y(1) 0.28 C.h(1)],G.inferno,log10(tk)/log10(300),{'1','10','100'},'Energy (J m^{-3})',false,G);
    row_labels(fig,C,{'Depth (m)','Fraction of maximum'});
    key_strip(fig,0.12,{'mline',G.BL,'-',1.6,'o','Whole column'; 'mline',RC,'--',1.6,'s','Below 200 m'; ...
        'line',0.62*[1 1 1],'-',1.0,'','Mixed-layer depth (white in a)'},3,G);
    finish(fig,G,'Fig_Station_DepthTime.png');
end

%% amplitude ratio and distance
function figure_ratio(G,~)
    Q = load(find_file(G,'STATION_SWEEP_V21.mat'));
    ia = find(strcmp(Q.COLS,'A_I_his'));  ila = find(strcmp(Q.COLS,'lat'));  ilo = find(strcmp(Q.COLS,'lon'));
    if isempty(ia) || isempty(ila) || isempty(ilo), error('STATION_SWEEP_V21.mat lacks A_I_his, lat or lon'); end
    W = 18.3;  H = 8.2;  fig = new_figure(W,H);
    a1 = place(fig,1.35,1.95,5.2,5.6);  hold(a1,'on');  a3 = place(fig,6.75,1.95,1.9,5.6);  hold(a3,'on');  a2 = place(fig,10.6,1.95,7.2,5.6);  hold(a2,'on');
    PD = [];  PA = [];  xm = 0;  nst = 0;
    fprintf('\nAmplitude ratio   stations with a value, smallest and largest (%%)\n');
    for i = 1:numel(Q.allrows)
        A = Q.allrows{i};  if isempty(A), continue; end
        j = find(strcmpi(G.storm,char(A.name)));  if isempty(j), error('unknown TC %s',char(A.name)); end
        la = A.rows(:,ila);  lo = A.rows(:,ilo);  r = A.rows(:,ia);  c = G.tc(j,:);
        tr = strncmp(cellstr(A.kind),'track',5);  tr = tr(:);  d = km(la(1),lo(1),la,lo);  xm = max(xm,max(d(tr)));
        plot(a1,d(tr),r(tr),G.mk{j},'MarkerSize',6,'MarkerFaceColor',c,'MarkerEdgeColor','k','LineWidth',0.5);
        side = cellstr(A.kind);  side = side(:);  xs = 1*strcmp(side,'right')+2*strcmp(side,'left');
        if any(xs(~tr) == 0), error('%s: a station is not track, right or left',char(A.name)); end
        plot(a3,xs(~tr)+(j-2.5)*0.21,r(~tr),G.mk{j},'MarkerSize',6,'MarkerFaceColor','w','MarkerEdgeColor',c,'LineWidth',1.3);
        o = isfinite(r);  nst = nst+sum(o);  pd = [];  pa = [];
        for a = 1:numel(r)-1
            for b = a+1:numel(r)
                if o(a) && o(b), pd(end+1,1) = km(la(a),lo(a),la(b),lo(b));  pa(end+1,1) = abs(r(a)-r(b)); end
            end
        end
        plot(a2,pd,pa,G.mk{j},'MarkerSize',5,'MarkerFaceColor',c,'MarkerEdgeColor','k','LineWidth',0.4);
        PD = [PD; pd];  PA = [PA; pa];
        fprintf('  %-8s %d  %.0f %.0f\n',G.storm{j},sum(o),min(r(o)),max(r(o)));
    end
    b = (PD.'*PA)/(PD.'*PD);  r2 = 1-sum((PA-b*PD).^2)/sum((PA-mean(PA)).^2);
    fprintf('  %d stations, %d pairs up to %.0f km, %.1f points per 100 km, R2 %.2f\n',nst,numel(PD),max(PD),100*b,r2);
    xe = max(PD)*1.03;  plot(a2,[0 xe],b*[0 xe],'k-','LineWidth',1.4);
    text(0.03,0.96,sprintf('%.1f points per 100 km\n{\\itR}^2 = %.2f, %d pairs',100*b,r2,numel(PD)),'Parent',a2,'Units','normalized', ...
        'FontSize',7.5,'VerticalAlignment','top');
    set(a1,'XLim',[-0.03 1.04]*xm,'YLim',[20 100],'YTick',20:20:100);  set(a2,'XLim',[0 xe],'YLim',[0 45],'YTick',0:10:40);
    plot(a1,[-0.03 1.04]*xm,[70 70],'--','Color',0.4*[1 1 1],'LineWidth',1.0);
    plot(a3,[0.45 2.55],[70 70],'--','Color',0.4*[1 1 1],'LineWidth',1.0);
    set(a3,'XLim',[0.45 2.55],'XTick',[1 2],'XTickLabel',{'Right','Left'},'YLim',[20 100],'YTick',20:20:100,'YTickLabel',[]);
    text(1.03*xm,71,'70%','Parent',a1,'FontSize',7.5,'HorizontalAlignment','right','VerticalAlignment','bottom');
    dress(a1);  dress(a2);  dress(a3);  letter(a1,'a',-1.15,0.1);  letter(a2,'b',-1.15,0.1);
    xlabel(a1,'Distance from the first station (km)');  xlabel(a3,'100 km off');  ylabel(a1,'Amplitude at 100 m / mixed layer (%)');
    xlabel(a2,'Distance between the two stations (km)');  ylabel(a2,'Difference in the ratio (points)');
    key = {};  for j = 1:4, key(end+1,:) = {'marker',G.tc(j,:),'',6,G.mk{j},G.name{j}}; end
    key(end+1,:) = {'marker',[1 1 1],'',6,'o','Open: 100 km off the track'};
    key_strip(fig,0.12,key,5,G);
    finish(fig,G,'Fig_AI_Displacement.png');
end

%% mooring figure
function figure_mooring(G,~)
    f = G.moor;
    if ~exist(f,'file'), f = find_file(G,'Fig_Q12_Mooring.png'); end
    copyfile(f,fullfile(G.out,'Fig_Q12_Mooring.png'));
    fprintf('\ncopied Fig_Q12_Mooring.png from %s\n',f);
end

%% settings and data
function G = settings(data,out)
    G.data = data;  G.out = out;
    G.storm = {'KYARR','AMPHAN','FANI','TAUKTAE'};
    G.name  = {'Kyarr (AS)','Amphan (BoB)','Fani (BoB)','Tauktae (AS)'};
    G.cal   = {'Oct-Nov 2019','May 2020','Apr-May 2019','May 2021'};
    G.step  = [2 1 2 1];   % days between date labels
    G.tc = [0.83 0.37 0.00; 0.00 0.45 0.70; 0.00 0.62 0.45; 0.80 0.47 0.65];  G.mk = {'o','s','^','d'};
    G.BL = [31 95 168]/255;  G.OR = [217 115 13]/255;  G.PU = [91 42 134]/255;  G.nodata = 0.85*[1 1 1];
    v = [68 1 84; 71 44 122; 59 81 139; 44 113 142; 33 144 141; 39 173 129; 92 200 99; 170 220 50; 253 231 37]/255;
    n = [0 0 4; 31 12 72; 85 15 109; 136 34 106; 186 54 85; 227 89 51; 249 140 10; 249 201 50; 252 255 164]/255;
    c = [226 217 226; 125 165 196; 94 101 183; 78 33 119; 47 20 54; 113 31 73; 176 88 81; 206 164 143; 226 217 226]/255;
    G.viridis = interp1(linspace(0,1,9),v,linspace(0,1,256));
    G.inferno = interp1(linspace(0,1,9),n,linspace(0,1,256));
    G.cyclic  = interp1(linspace(0,1,9),c,linspace(0,1,256));
end

function f = find_file(G,name)
    f = fullfile(G.data,name);  if exist(f,'file'), fprintf('using %s\n',f);  return; end
    h = dir(fullfile(G.data,'**',name));
    if isempty(h), error('cannot find %s in %s',name,G.data); end
    [~,k] = max([h.datenum]);  f = fullfile(h(k).folder,h(k).name);  fprintf('using %s (%s)\n',f,h(k).date);
end

function D = load_storms(G)
    keep = {'z','MLD_m','MLD_wake','WindStress_Nm2','WindStress_right_Nm2','WindStress_left_Nm2','WindPower_NI_Wm2','WindWork_pos_Jm2', ...
        'WindWork_signed_Jm2','NIKE_broadband_Jm2','NIKE_coherent_Jm2','NIKE_centroid_m','NIKE_coherent_z_save','NIKE_broadband_z_save', ...
        'NIKE_band_z_save','NIKE_coherent_z_right','NIKE_coherent_z_left','phase_tau_uI_deg','NIKE_coherent_right_Jm2','NIKE_coherent_left_Jm2', ...
        'Asymmetry_Ratio','ILD_m','BLT_m','st_lat','st_lon','NIKE_band_Jm2_wake','NIKE_band_below200_Jm2_wake','NIKE_band_z_wake'};
    for j = 1:4
        f = find_file(G,[G.storm{j} '_V21.mat']);  Q = load(f);
        S = struct();
        for k = 1:numel(keep)
            if ~isfield(Q,keep{k}), error('%s has no %s',f,keep{k}); end
            x = double(Q.(keep{k}));  if isvector(x), x = x(:); end
            S.(keep{k}) = x;
        end
        S.t = as_num(Q.time_tc);  S.tw = as_num(Q.time_wake);  nz = numel(S.z);
        for k = {'NIKE_coherent_z_save','NIKE_broadband_z_save','NIKE_band_z_save','NIKE_coherent_z_right','NIKE_coherent_z_left','NIKE_band_z_wake'}
            if size(S.(k{1}),2) ~= nz, S.(k{1}) = S.(k{1}).'; end    % time x depth
        end
        D.(G.storm{j}) = S;
    end
end

function t = as_num(t)
    if ~isnumeric(t), t = datenum(t); end
    t = double(t(:));
end

%% text file with the values of all figures
function write_values(G,D,file)
    id = fopen(file,'w');  if id < 0, error('cannot write %s. Close it if it is open.',file); end
    fprintf(id,'VALUES OF THE FIGURES OF THE MAIN PAPER, written %s\n',datestr(now,'dd mmm yyyy HH:MM'));
    fprintf(id,'Energy and work in kJ m-2, stress in N m-2, power in W m-2, depth in m, times in UTC.\n');
    fprintf(id,'fit: coherent NIKE from the fit at f. band: band-passed 0.70f to 1.50f. ML: mixed layer.\n');
    PART = {@values1,@values2,@values3,@values4,@values5,@values6,@values7,@values_station,@values_ratio};
    NAME = {'FIGURE 1   Fig01_Tracks_Region.png','FIGURE 2   Fig02_Storm_Forcing.png','FIGURE 3   Fig03_NIKE_S_Phase.png', ...
        'FIGURE 4   Fig04_Vertical_NIKE.png','FIGURE 5   Fig05_Vertical_Propagation.png','FIGURE 6   Fig06_Partition_Rotary.png', ...
        'FIGURE 7   Fig07_RightLeft_Asymmetry.png','FIXED STATIONS   Fig_Station_DepthTime.png','AMPLITUDE RATIO   Fig_AI_Displacement.png'};
    for k = 1:numel(PART)
        fprintf(id,'\n%s\n%s\n',repmat('=',1,78),NAME{k});
        try
            PART{k}(id,G,D);
        catch err
            fprintf(id,'NOT WRITTEN: %s\n',err.message);  fprintf('  values of %s not written: %s\n',NAME{k},err.message);
        end
    end
    fprintf(id,'\n%s\nMOORING   Fig_Q12_Mooring.png\nDrawn with the mooring comparison.\n',repmat('=',1,78));
    fclose(id);  fprintf('\nvalues of all figures written to %s\n',file);
end

function table_row(id,name,form,x)
% one line: a quantity and its value for each of the four TCs
    c = '';  for j = 1:4, if iscell(x), v = x{j}; else, v = sprintf(form,x(j)); end, c = [c sprintf('%16s',v)]; end
    fprintf(id,'%-42s%s\n',name,c);
end

function s = peak_time(t,y), [~,k] = max(y);  s = datestr(t(k),'dd mmm HH:MM'); end

function top(id,G), table_row(id,'','',G.storm); end

function values1(id,G,~)
    CSV = {'Kyarr.csv','Amphan.csv','Fani_v2.csv','Tauktae.csv'};  a = cell(1,4);  b = a;  n = zeros(1,4);  v = n;  c = a;
    for j = 1:4
        [t,la,lo,w] = read_track(fullfile(G.track,CSV{j}));  t = as_num(t);  n(j) = numel(la);  v(j) = max(w);  a{j} = datestr(t(1),'dd mmm HH:MM');
        b{j} = datestr(t(end),'dd mmm HH:MM');  [~,k] = max(w);  c{j} = sprintf('%.1fN %.1fE',la(k),lo(k));
    end
    top(id,G);  table_row(id,'track points','%d',n);  table_row(id,'first point','',a);  table_row(id,'last point','',b);
    table_row(id,'largest wind (kt)','%.0f',v);  table_row(id,'position at first largest wind','',c);
end

function values2(id,G,D)
    X = zeros(6,4);  T = cell(2,4);
    for j = 1:4
        S = D.(G.storm{j});  y = S.WindStress_Nm2(:);  p = S.WindPower_NI_Wm2(:);
        X(:,j) = [nmean(y) max(y) nmean(p) 100*mean(p(isfinite(p)) > 0) last_of(S.WindWork_signed_Jm2(:))/1e3 last_of(S.WindWork_pos_Jm2(:))/1e3];
        T{1,j} = peak_time(S.t,y);  T{2,j} = peak_time(S.t,p);
    end
    top(id,G);  table_row(id,'(a) mean stress','%.3f',X(1,:));  table_row(id,'(a) peak stress','%.3f',X(2,:));  table_row(id,'(a) time of the peak','',T(1,:));
    table_row(id,'(b) mean near-inertial power','%+.4f',X(3,:));  table_row(id,'(b) time of the largest power','',T(2,:));
    table_row(id,'(b) steps with power into the ocean (%)','%.1f',X(4,:));
    table_row(id,'(c) work at the end, signed','%+.2f',X(5,:));  table_row(id,'(c) work at the end, positive steps only','%.2f',X(6,:));
    table_row(id,'(c) signed / positive (%)','%.0f',100*X(5,:)./X(6,:));
end

function values3(id,G,D)
    R = load(find_file(G,'RMAX_WDR.mat'));  X = zeros(12,4);  T = cell(2,4);
    for j = 1:4
        S = D.(G.storm{j});  w = S.NIKE_broadband_Jm2(:)/1e3;  c = S.NIKE_coherent_Jm2(:)/1e3;  y = double(R.OUT.(G.storm{j}).S(:));  y = y(isfinite(y));
        p = S.phase_tau_uI_deg(:);  p = p(isfinite(p));
        X(:,j) = [max(w) max(c) nmedian(y) min(y) max(y) 100*mean(y >= 0.7 & y <= 1.3) 100*mean(y > 1.3) 100*mean(y < 0.7) nmedian(p) 100*mean(abs(p) < 45) numel(p) sum(isfinite(c))];
        T(:,j) = {peak_time(S.t,w); peak_time(S.t,c)};
    end
    top(id,G);  table_row(id,'(a) peak windowed energy','%.2f',X(1,:));  table_row(id,'(a) time of the peak','',T(1,:));
    table_row(id,'(a) peak coherent NIKE','%.2f',X(2,:));  table_row(id,'(a) time of the peak','',T(2,:));  table_row(id,'(a) steps with coherent NIKE','%d',X(12,:));
    table_row(id,'(b) S, median','%.2f',X(3,:));  table_row(id,'(b) S, smallest','%.2f',X(4,:));  table_row(id,'(b) S, largest','%.2f',X(5,:));
    table_row(id,'(b) steps resonant, 0.7 to 1.3 (%)','%.1f',X(6,:));  table_row(id,'(b) steps super-resonant (%)','%.1f',X(7,:));
    table_row(id,'(b) steps sub-resonant (%)','%.1f',X(8,:));  table_row(id,'(c) phase, median (degrees)','%.1f',X(9,:));
    table_row(id,'(c) steps aligned within 45 degrees (%)','%.1f',X(10,:));  table_row(id,'(c) steps with a phase','%d',X(11,:));
end

function values4(id,G,D)
    X = zeros(16,4);
    for j = 1:4
        S = D.(G.storm{j});  m = S.MLD_m(isfinite(S.MLD_m));  b = S.BLT_m(isfinite(S.BLT_m));
        ce = S.NIKE_centroid_m(S.NIKE_coherent_Jm2 > 0);  A = S.NIKE_coherent_z_save;  B = S.NIKE_broadband_z_save;
        [a,k] = max(A(:));  [~,iz] = ind2sub(size(A),k);  [e,k] = max(B(:));  [~,iw] = ind2sub(size(B),k);
        X(:,j) = [mean(m) m(1) median(m(1:5)) min(m) max(m) nmean(S.ILD_m) mean(b) 100*mean(b > 5) numel(m) nmean(ce) nmedian(ce) max(ce) a S.z(iz) e S.z(iw)];
    end
    top(id,G);  N = {'ML depth, mean','ML depth, first step','ML depth before the TC (median of 5 steps)','ML depth, smallest','ML depth, largest','isothermal layer depth, mean', ...
        'barrier layer, mean','steps with barrier layer above 5 m (%)','steps with a mixed layer','(a) energy-weighted depth, mean','(a) energy-weighted depth, median', ...
        '(a) energy-weighted depth, largest','(a) largest coherent energy (J m-3)','(a) at depth','(b) largest windowed energy (J m-3)','(b) at depth'};
    F = {'%.1f','%.1f','%.1f','%.1f','%.1f','%.1f','%.1f','%.1f','%d','%.1f','%.1f','%.1f','%.0f','%.0f','%.0f','%.0f'};
    for k = 1:numel(N), table_row(id,N{k},F{k},X(k,:)); end
end

function values5(id,G,D)
    l = zeros(1,4);  X = zeros(4,4);
    for j = 1:4
        S = D.(G.storm{j});  V = load(find_file(G,[G.storm{j} '_vertprop.mat']));  l(j) = 2*pi/abs(nmedian(double(V.mslopes(:))));
        X(:,j) = [share(S.NIKE_band_z_save,S.z,200) share(S.NIKE_coherent_z_save,S.z,200) share(S.NIKE_band_z_save,S.z,100) share(S.NIKE_coherent_z_save,S.z,100)];
    end
    top(id,G);  c = compose_int(round(l));  c{4} = 'not resolved';  table_row(id,'(b) vertical wavelength (m)','',c);
    table_row(id,'(c) below 200 m, band (%)','%.1f',X(1,:));  table_row(id,'(c) below 200 m, fit (%)','%.1f',X(2,:));
    table_row(id,'    below 100 m, band (%)','%.1f',X(3,:));  table_row(id,'    below 100 m, fit (%)','%.1f',X(4,:));
end

function values6(id,G,D)
    Q = load(find_file(G,'ROTARY_CELLS.mat'));  nu = double(Q.NU(:));  w = nu >= 0.5 & nu <= 2;  X = zeros(16,4);  T = cell(2,4);
    for j = 1:4
        S = D.(G.storm{j});  q = split_ml(S.NIKE_band_z_save,S.z,S.MLD_m)/1e3;  f = split_ml(S.NIKE_coherent_z_save,S.z,S.MLD_m)/1e3;
        R = Q.R.(G.storm{j});  cw = pick(R.CWA,nu);  cb = pick(R.CWB,nu);  cc = pick(R.CCA,nu);  n = nu(w);  [pk,k] = max(cw(w));  [~,i] = min(abs(nu-n(k)));
        b = sum(q,2);  c = sum(f,2);  o = c > 0;  q(~o,:) = NaN;  f(~o,:) = NaN;   % means over the steps with energy
        X(:,j) = [below(q) below(f) nmean(q(:,1)) nmean(q(:,2)) nmean(f(:,1)) nmean(f(:,2)) max(b) max(c) nmean(f(:,1))/nmean(q(:,1)) nmean(f(:,2))/nmean(q(:,2)) nmean(c)/nmean(b) ...
            n(k) double(R.RCA(1)) pk cw(i)/cb(i) cw(i)/cc(i)];
        T(:,j) = {peak_time(S.t,b); peak_time(S.t,c)};
    end
    top(id,G);  N = {'(a) below the ML, band (%)','(a) below the ML, fit (%)','(a) mean energy within the ML, band','(a) mean energy below the ML, band','(a) mean energy within the ML, fit', ...
        '(a) mean energy below the ML, fit','(a) peak, band','(a) peak, fit','    fit / band within the ML','    fit / band below the ML','    fit / band, whole column', ...
        '(b) clockwise peak, frequency / f','(b) rotary coefficient','(b) clockwise peak power (m2 s-2)','(b) clockwise after / before, at the peak','(b) clockwise / counter-clockwise, at peak'};
    F = {'%.1f','%.1f','%.2f','%.2f','%.2f','%.2f','%.2f','%.2f','%.3f','%.3f','%.3f','%.2f','%.2f','%.3f','%.1f','%.1f'};
    for k = 1:numel(N)
        table_row(id,N{k},F{k},X(k,:));  if k == 7 || k == 8, table_row(id,'(a) time of the peak','',T(k-6,:)); end
    end
end

function values7(id,G,D)
    X = zeros(19,4);
    for j = 1:4
        S = D.(G.storm{j});  R = S.NIKE_coherent_right_Jm2(:)/1e3;  L = S.NIKE_coherent_left_Jm2(:)/1e3;  q = S.Asymmetry_Ratio(isfinite(S.Asymmetry_Ratio));
        r = split_ml(S.NIKE_coherent_z_right,S.z,S.MLD_m)/1e3;  l = split_ml(S.NIKE_coherent_z_left,S.z,S.MLD_m)/1e3;
        g = sum(r,2) > 0 & sum(l,2) > 0;  r = r(g,2);  l = l(g,2);  a = S.WindStress_right_Nm2(:);  b = S.WindStress_left_Nm2(:);
        X(:,j) = [nmean(R) nmean(L) nmean(R)/nmean(L) max(R) max(L) median(q) min(q) max(q) 100*mean(q > 1.5) 100*mean(q < 0.67) numel(q) ...
            mean(r) std(r) mean(l) std(l) mean(r)/mean(l) sum(g) nmean(a)/nmean(b) nmean(a)-nmean(b)];
    end
    top(id,G);  N = {'(a) mean energy, right','(a) mean energy, left','(a) right / left of the means','(a) peak, right','(a) peak, left','(b) right / left, median','(b) right / left, smallest', ...
        '(b) right / left, largest (limited to 10)','(b) steps above 1.5 (%)','(b) steps below 0.67 (%)','(b) steps with a ratio','(c) below the ML, right, mean','(c) below the ML, right, st. dev.', ...
        '(c) below the ML, left, mean','(c) below the ML, left, st. dev.','(c) below the ML, right / left','(c) steps used','(d) stress, right / left','(d) stress, right minus left'};
    F = {'%.2f','%.2f','%.2f','%.2f','%.2f','%.2f','%.2f','%.2f','%.1f','%.1f','%d','%.2f','%.2f','%.2f','%.2f','%.2f','%d','%.2f','%+.3f'};
    for k = 1:numel(N), table_row(id,N{k},F{k},X(k,:)); end
end

function values_station(id,G,D)
    X = zeros(9,4);  P = cell(4,4);
    for j = 1:4
        S = D.(G.storm{j});  t = S.tw;  c = S.NIKE_band_Jm2_wake(:);  d = S.NIKE_band_below200_Jm2_wake(:);  [mc,ic] = max(c);  [md,k] = max(d);  m = S.MLD_wake(isfinite(S.MLD_wake));
        cut = numel(t)-k <= 5;  lag = sprintf('%.2f',t(k)-t(ic));  if cut, lag = ['>= ' lag]; end
        P(:,j) = {sprintf('%.2fN %.2fE',S.st_lat(1),S.st_lon(1)); datestr(t(1),'dd mmm HH:MM'); datestr(t(end),'dd mmm HH:MM'); lag};
        X(:,j) = [mc/1e3 t(ic)-t(1) c(end)/mc md/1e3 t(k)-t(1) d(end)/md mean(m) min(m) max(m)];
    end
    top(id,G);  table_row(id,'station','',P(1,:));  table_row(id,'record from','',P(2,:));  table_row(id,'record to','',P(3,:));
    N = {'(b) whole column, maximum','(b) day of the maximum','(b) at the end / maximum','(b) below 200 m, maximum','(b) day of the maximum','(b) at the end / maximum', ...
        'ML depth, mean','ML depth, smallest','ML depth, largest'};
    F = {'%.2f','%.2f','%.2f','%.3f','%.2f','%.2f','%.1f','%.1f','%.1f'};
    for k = 1:6, table_row(id,N{k},F{k},X(k,:)); end
    table_row(id,'(b) lag of the deep maximum (days)','',P(4,:));  for k = 7:9, table_row(id,N{k},F{k},X(k,:)); end
    fprintf(id,'>= : the deep maximum lies within the last 5 steps of the record.\n');
end

function values_ratio(id,G,~)
    Q = load(find_file(G,'STATION_SWEEP_V21.mat'));  ia = find(strcmp(Q.COLS,'A_I_his'));  ila = find(strcmp(Q.COLS,'lat'));  ilo = find(strcmp(Q.COLS,'lon'));
    PD = [];  PA = [];  all = [];
    fprintf(id,'Amplitude at 100 m, 2 days after the mixed-layer maximum, over the mixed-layer amplitude (%%)\n%-9s%-9s%8s%9s%14s%9s\n','TC','station','lat','lon','from first km','ratio');
    for i = 1:numel(Q.allrows)
        A = Q.allrows{i};  if isempty(A), continue; end
        kd = cellstr(A.kind);  la = A.rows(:,ila);  lo = A.rows(:,ilo);  r = A.rows(:,ia);
        for k = 1:numel(r)
            c = 'none';  if isfinite(r(k)), c = sprintf('%.1f',r(k)); end
            fprintf(id,'%-9s%-9s%8.2f%9.2f%14.0f%9s\n',char(A.name),kd{k},la(k),lo(k),km(la(1),lo(1),la(k),lo(k)),c);
            for b = k+1:numel(r), if isfinite(r(k)+r(b)), PD(end+1,1) = km(la(k),lo(k),la(b),lo(b));  PA(end+1,1) = abs(r(k)-r(b)); end, end
        end
        all = [all; r(isfinite(r))];
    end
    b = (PD.'*PA)/(PD.'*PD);
    fprintf(id,'stations with a ratio %d, smallest %.1f, largest %.1f, median %.1f, at or above 70%%: %d\n',numel(all),min(all),max(all),median(all),sum(all >= 70));
    fprintf(id,'(b) pairs %d, largest distance %.0f km, %.2f points per 100 km, R2 %.3f\n',numel(PD),max(PD),100*b,1-sum((PA-b*PD).^2)/sum((PA-mean(PA)).^2));
end

%% calculations
function s = layer(p,z,a,b)
% integral of the profile from a to b
    o = isfinite(p);  s = NaN;  if sum(o) < 2, return; end
    z = z(o);  p = p(o);  b = min(b,z(end));  s = 0;  if b <= a, return; end
    x = [a; z(z > a & z < b); b];  s = trapz(x,interp1(z,p,x));
end

function q = split_ml(A,z,M)
% energy above and below the mixed layer at each step
    q = nan(numel(M),2);
    for i = 1:numel(M)
        if isfinite(M(i)), p = A(i,:).';  q(i,:) = [layer(p,z,0,M(i)) layer(p,z,M(i),700)]; end
    end
end

function x = below(q)
    s = sum(q,2);  o = isfinite(s) & s > 0;  x = 100*mean(q(o,2)./s(o));
end

function x = share(A,z,e)
% percent of the mean profile below depth e
    p = zeros(numel(z),1);  for k = 1:numel(z), p(k) = nmean(A(:,k)); end
    x = 100*layer(p,z,e,700)/layer(p,z,0,700);
end

function y = pick(A,nu)
    A = double(A);  if size(A,1) ~= numel(nu), A = A.'; end
    y = A(:,1);   % surface level
end

function d = km(la0,lo0,la,lo)
    a = sind((la-la0)/2).^2+cosd(la0)*cosd(la).*sind((lo-lo0)/2).^2;  d = 2*6371*asin(min(1,sqrt(a)));
end

function m = nmean(x),   m = mean(x(isfinite(x)));   end
function m = nmedian(x), m = median(x(isfinite(x))); end
function x = last_of(x), x = x(isfinite(x));  x = x(end); end
function l = padded(y,p), a = min([y(:);0]);  b = max([y(:);0]);  l = [a b]+[-1 1]*p*(b-a); end
function s = compose_int(x), s = cell(1,numel(x));  for k = 1:numel(x), s{k} = sprintf('%d',x(k)); end, end

%% drawing
function fig = new_figure(W,H)
    fig = figure('Color','w','Units','centimeters','Position',[1 1 W H],'PaperUnits','centimeters', ...
        'PaperSize',[W H],'PaperPositionMode','manual','PaperPosition',[0 0 W H],'InvertHardcopy','off');
    setappdata(fig,'cm',[W H]);
    set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial','DefaultAxesFontSize',7,'DefaultTextFontSize',7);
end

function ax = place(fig,x,y,w,h)
% axes at a position in cm
    s = getappdata(fig,'cm');
    ax = axes('Parent',fig,'Position',[x/s(1) y/s(2) w/s(1) h/s(2)]);  setappdata(ax,'cm',[w h]);  hold(ax,'on');
end

function C = col_layout(W,y,h,right)
    C.gap = 0.95;  if right > 1, C.gap = 0.35; end
    C.w = (W-1.35-right-3*C.gap)/4;  C.x = 1.35+(0:3)*(C.w+C.gap);  C.y = y;  C.h = h;
    C.ax = @(i,j,fig) findobj(fig,'Type','axes','Tag',sprintf('p%d%d',i,j));
end

function [fig,C] = grid_figure(W,h,key,right)
    if nargin < 4, right = 0.25; end
    gap = 0.75;  top = 1.2;  if right > 1, top = 0.75;  gap = 0.4; end
    n = numel(h);  H = top+sum(h)+(n-1)*gap+key+0.35;  y = zeros(1,n);  y(1) = H-top-h(1);
    for i = 2:n, y(i) = y(i-1)-gap-h(i); end
    fig = new_figure(W,H);  C = col_layout(W,y,h,right);
end

function ax = cell_axes(fig,C,i,j)
    ax = place(fig,C.x(j),C.y(i),C.w,C.h(i));  set(ax,'Tag',sprintf('p%d%d',i,j));  dress(ax);
end

function dress(ax)
    set(ax,'FontName','Arial','FontSize',7,'LineWidth',0.6,'TickDir','out','Layer','top','Box','off','TickLength',0.075/max(getappdata(ax,'cm'))*[1 1]);
    set(get(ax,'XLabel'),'FontSize',7.5);  set(get(ax,'YLabel'),'FontSize',7.5);
end

function put(ax,x,y,s,varargin)
% text at a distance in cm from the lower left corner of the axes
    c = getappdata(ax,'cm');
    text(x/c(1),y/c(2),s,'Parent',ax,'Units','normalized','FontName','Arial',varargin{:});
end

function head(ax,s,up)
    c = getappdata(ax,'cm');
    put(ax,c(1)/2,c(2)+up,s,'FontSize',8.5,'FontWeight','bold','HorizontalAlignment','center','VerticalAlignment','bottom');
end

function note(ax,s)
    c = getappdata(ax,'cm');  put(ax,c(1),c(2)+0.07,s,'FontSize',7,'HorizontalAlignment','right','VerticalAlignment','bottom');
end

function letter(ax,l,x,up)
    c = getappdata(ax,'cm');  put(ax,x,c(2)+up,l,'FontSize',10,'FontWeight','bold','VerticalAlignment','bottom');
end

function row_labels(fig,C,s)
    for i = 1:numel(s)
        ax = C.ax(i,1,fig);  ylabel(ax,s{i},'FontSize',7.5,'FontName','Arial');  letter(ax,char('a'+i-1),-1.2,0.07);
    end
end

function date_axis(ax,t,step,labels,name)
    d = ceil(t(1)-1e-6):step:floor(t(end)+1e-6);
    if numel(d) > 1 && step == 2, d = d + mod(day_of(d(1)),2)*(d(1)+1 <= t(end));  d = d(d <= t(end)); end
    set(ax,'XLim',t([1 end]),'XTick',d);
    if labels, l = cell(1,numel(d));  for k = 1:numel(d), l{k} = datestr(d(k),'dd'); end
        set(ax,'XTickLabel',l);  xlabel(ax,name,'FontSize',7.5,'FontName','Arial');
    else, set(ax,'XTickLabel',[]);
    end
end

function d = day_of(t), v = datevec(t);  d = v(3); end

function area_line(ax,t,y,c,a)
% line with shading down to zero, missing steps left out
    hold(ax,'on');  o = isfinite(y);  t = t(o);  y = y(o);
    fill([t; flipud(t)],[y; zeros(size(y))],c,'Parent',ax,'EdgeColor','none','FaceAlpha',a);
    plot(ax,t,y,'-','Color',c,'LineWidth',1.3);
end

function fill_sign(ax,t,y,cp,cn)
% shading in one colour above zero and in another below it
    o = isfinite(y);  t = t(o);  y = y(o);  k = find(y(1:end-1).*y(2:end) < 0);
    tz = t(k)-y(k).*(t(k+1)-t(k))./(y(k+1)-y(k));  [tt,i] = sort([t; tz]);  yy = [y; zeros(size(tz))];  yy = yy(i);
    fill([tt; flipud(tt)],[max(yy,0); zeros(size(yy))],cp,'Parent',ax,'EdgeColor','none','FaceAlpha',0.5);
    fill([tt; flipud(tt)],[min(yy,0); zeros(size(yy))],cn,'Parent',ax,'EdgeColor','none','FaceAlpha',0.6);
end

function white_line(ax,t,y)
    o = isfinite(y);  plot(ax,t(o),y(o),'w-','LineWidth',1.4);
end

function band(ax,t,y,c)
    fill([t(1) t(end) t(end) t(1)],y([1 1 2 2]),c,'Parent',ax,'EdgeColor','none');
end

function bar_at(ax,x,y,w,c,y0)
    if nargin < 6, y0 = 0; end
    fill(x+w/2*[-1 1 1 -1],[y0 y0 y y],c,'Parent',ax,'EdgeColor','k','LineWidth',0.5);
end

function whisker(ax,x,m,s)
    plot(ax,[x x],m+[-s s],'k-','LineWidth',0.8);  plot(ax,x+[-0.07 0.07],m+[s s],'k-','LineWidth',0.8);
    plot(ax,x+[-0.07 0.07],m-[s s],'k-','LineWidth',0.8);
end

function depth_time(ax,t,z,A,bad,lim,islog,cm,zmax)
% colour image of a time x depth field on an even depth grid, grey where there are no data
    zi = (0:2:zmax).';  F = nan(numel(zi),numel(t));  A(bad) = NaN;
    for i = 1:numel(t)
        o = isfinite(A(i,:));
        if sum(o) > 1, F(:,i) = interp1(z(o),A(i,o).',zi); end
    end
    e = find(any(isfinite(F),1));
    for i = e(1)+1:e(end)-1   % one missing step is filled from its neighbours
        if ~any(isfinite(F(:,i))), F(:,i) = 0.5*(F(:,i-1)+F(:,i+1)); end
    end
    if islog, F(F < 1e-12) = 1e-12;  F = log10(F);  lim = log10(lim); end
    image(ax,t([1 end]),[0 zmax],to_rgb(F,cm,lim,0.85*[1 1 1]));  hold(ax,'on');
    set(ax,'YDir','reverse','YLim',[0 zmax],'YTick',0:100:zmax);  dress(ax);
end

function rgb = to_rgb(F,cm,lim,empty)
% field to rgb image
    n = size(cm,1);  k = round(1+(n-1)*(F-lim(1))/(lim(2)-lim(1)));  o = isfinite(k);  k(~o) = 1;  k = min(max(k,1),n);
    rgb = zeros([size(F) 3]);
    for c = 1:3
        x = cm(k(:),c);  if ~isempty(empty), x(~o(:)) = empty(c); end
        rgb(:,:,c) = reshape(x,size(F));
    end
end

function colour_bar(fig,p,cm,at,labels,name,down,G)
% colour bar drawn as an image: p in cm, at = tick positions from 0 to 1
    ax = place(fig,p(1),p(2),p(3),p(4));  n = size(cm,1);
    image(ax,[0 1],[0 1],reshape(cm,[n 1 3]));
    set(ax,'YDir','normal','XTick',[],'YAxisLocation','right','YLim',[0 1],'XLim',[0 1],'YTick',at,'YTickLabel',labels);
    if down, set(ax,'YDir','reverse'); end
    dress(ax);  set(ax,'Box','on','TickLength',[0 0]);  ylabel(ax,name,'FontSize',7.5,'FontName','Arial');
end

function key_strip(fig,y,item,ncol,G)
% legend below the panels
    s = getappdata(fig,'cm');  n = size(item,1);  nr = ceil(n/ncol);  rh = 0.46;
    ax = place(fig,0.6,y,s(1)-0.9,nr*rh);  hold(ax,'on');  set(ax,'Visible','off','XLim',[0 s(1)-0.9],'YLim',[0 nr*rh]);
    len = zeros(1,n);  for k = 1:n, len(k) = numel(regexprep(item{k,6},'\\it|[{}\\_^]','')); end
    w = zeros(1,ncol);  for c = 1:ncol, w(c) = 1.25+0.128*max(len(c:ncol:n)); end
    free = max(s(1)-0.9-sum(w),0)/ncol;  x = free/2+[0 cumsum(w(1:end-1)+free)];
    for k = 1:n
        c = mod(k-1,ncol)+1;  r = floor((k-1)/ncol);  yy = (nr-r-0.5)*rh;  a = x(c);  q = item(k,:);
        switch q{1}
            case 'patch'
                f = q{2};  if q{4} < 1, f = f+(1-q{4})*(1-f); end
                fill(a+[0 0.75 0.75 0],yy+0.13*[-1 -1 1 1],f,'Parent',ax,'EdgeColor',0.7*[1 1 1],'LineWidth',0.3);
            case 'line'
                plot(ax,a+[0 0.75],[yy yy],q{3},'Color',q{2},'LineWidth',q{4});
            case 'wline'   % light line on a dark ground
                fill(a+[0 0.75 0.75 0],yy+0.15*[-1 -1 1 1],[0.35 0.1 0.35],'Parent',ax,'EdgeColor','none');
                plot(ax,a+[0.03 0.72],[yy yy],q{3},'Color',q{2},'LineWidth',q{4});
            case 'mline'
                plot(ax,a+[0 0.75],[yy yy],q{3},'Color',q{2},'LineWidth',q{4});
                plot(ax,a+0.375,yy,q{5},'MarkerSize',4.5,'MarkerFaceColor',q{2},'MarkerEdgeColor',q{2});
            case 'marker'
                plot(ax,a+0.375,yy,q{5},'MarkerSize',q{4},'MarkerFaceColor',q{2},'MarkerEdgeColor',[0.1 0.1 0.1],'LineWidth',0.6);
            case 'ring'
                plot(ax,a+0.375,yy,'o','MarkerSize',q{4},'MarkerFaceColor','none','MarkerEdgeColor',q{2},'LineWidth',1.1);
        end
        text(a+0.9,yy,q{6},'Parent',ax,'FontSize',7.5,'FontName','Arial','VerticalAlignment','middle');
    end
end

function finish(fig,G,name)
    f = fullfile(G.out,name);  print(fig,f,'-dpng','-r400');  close(fig);  fprintf('saved %s\n',name);
end
