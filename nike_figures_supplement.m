% Figures of the supporting information (S9 is in nike_sla_environment.m)
% reads the saved mat files only
% extra files: S1 (MLD_SIGMA.mat), S2 (all_qc.txt, ARGO_DENSITY.mat), S3 (ROTARY_CELLS.mat),
%   S4 (PUMPING_TRACK.mat), S7 (RADIUS_SENSITIVITY_V21.mat), S10 (RMAX_WDR.mat, ROTARY_CELLS.mat),
%   S12 (EXACT_WIND_WORK_v2.mat, HYCOM_OWN_STRESS.mat)
% the values in the figures are saved in Support_Figures_QC.txt

clc; clear; close all;

ROOT_DIR   = 'results';
DATA_DIR   = 'results';
ARGO_FILE  = 'results/all_qc.txt';   % from argo_hycom_validation.m
OUT_DIR    = fullfile(DATA_DIR,'SUPPORT_FIGURES');
DRAW       = [1:8 10:12];     % e.g. [3 5] for only S3 and S5

G = settings(DATA_DIR,OUT_DIR);
G.root = ROOT_DIR;  G.argo = ARGO_FILE;
if ~exist(OUT_DIR,'dir'), mkdir(OUT_DIR); end

QC = 'Support_Figures_QC.txt';  if numel(DRAW) < 11, QC = 'Support_Figures_QC_part.txt'; end
G.id = fopen(fullfile(OUT_DIR,QC),'w');  if G.id < 0, error('cannot write %s in %s. Close it if it is open.',QC,OUT_DIR); end
fprintf(G.id,'VALUES OF THE FIGURES OF THE SUPPORTING INFORMATION, written %s\n',datestr(now,'dd mmm yyyy HH:MM'));
fprintf(G.id,'fit: coherent NIKE from the fit at f. band: band-passed 0.70f to 1.50f. ML: mixed layer. Times in UTC.\n');

D = struct();
if any(ismember(DRAW,[1 5 6 8 10 11])), D = load_storms(G); end
JOB = {@figS1,@figS2,@figS3,@figS4,@figS5,@figS6,@figS7,@figS8,[],@figS10,@figS11,@figS12};
ok = true(1,12);
for k = DRAW
    try
        JOB{k}(G,D);
    catch err
        ok(k) = false;  fprintf(G.id,'\nFIGURE S%d NOT DRAWN: %s\n',k,err.message);
        fprintf('\n  FIGURE S%d NOT DRAWN: %s\n',k,err.message);
        if ~isempty(err.stack), fprintf('      in %s, line %d\n',err.stack(1).name,err.stack(1).line); end
    end
end
fclose(G.id);
fprintf('\n%d of %d figures and %s are in %s\n',sum(ok(DRAW)),numel(DRAW),QC,OUT_DIR);
if ~all(ok(DRAW)), fprintf('Figure(s) S%s failed.\n',num2str(DRAW(~ok(DRAW)))); end

%% text file with the values
function say(G,varargin)
% print on screen and in the text file
    fprintf(varargin{:});  fprintf(G.id,varargin{:});
end

function open_table(G,name)
    say(G,'\n%s\n%s\n',repmat('=',1,108),name);  table_row(G,'','',G.storm);
end

function table_row(G,name,form,x)
% one line: a quantity and its value for each of the four TCs
    c = '';  for j = 1:4, if iscell(x), v = x{j}; else, v = sprintf(form,x(j)); end, c = [c sprintf('%16s',v)]; end
    say(G,'%-44s%s\n',name,c);
end

%% FIGURE S1: mixed-layer criteria
function figS1(G,D)
    CLIM = [35 25 25 30];   % monthly Argo climatology, m
    X = load(find_file(G,'MLD_SIGMA.mat'));  X = X.M;
    W = 18.3;  h = [3.0 3.0];  H = 0.75+3.0+1.45+3.0+2.55;  fig = new_figure(W,H);  C = col_layout(W,[H-0.75-3.0 2.55],h,0.25);
    col = {0.45*[1 1 1],G.BL,[194 59 34]/255,G.PU};  sty = {':','-','--','-.'};  wd = [1.4 1.8 1.2 1.2];  GR = [27 127 75]/255;
    lb = {'\DeltaT 0.2','\Delta\sigma_\theta 0.03','\Delta\sigma_\theta 0.125','\DeltaT 0.5'};
    MN = zeros(4,4);  SD = MN;  ns = zeros(1,4);
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;  A = X.(G.storm{j}).track.mld(:,[5 1 2 6]);
        if max(abs(A(:,2)-S.MLD_m(:))) > 1e-6, error('%s: MLD_SIGMA.mat and the V21 file do not agree',G.storm{j}); end
        A(~isfinite(S.MLD_m(:)),:) = NaN;   % steps used by the main analysis
        ax = cell_axes(fig,C,1,j);  plot(ax,t([1 end]),CLIM(j)*[1 1],'-','Color',GR,'LineWidth',1.0);
        for q = 1:4
            y = A(:,q);  y(y >= 100-1e-6 | y <= 5+1e-6) = NaN;  o = isfinite(y);
            plot(ax,t(o),y(o),sty{q},'Color',col{q},'LineWidth',wd(q));
        end
        set(ax,'YDir','reverse','YLim',[0 80],'YTick',0:20:80);  if max(A(:)) > 80, set(ax,'YLim',[0 100],'YTick',0:20:100); end
        head(ax,G.name{j},0.12);  date_axis(ax,t,G.step(j),true,G.cal{j});
        ax = cell_axes(fig,C,2,j);  m = zeros(1,4);  s = m;
        for q = 1:4, y = A(isfinite(A(:,q)),q);  m(q) = mean(y);  s(q) = std(y); end
        for q = 1:4
            bar_at(ax,q,m(q),0.62,col{q}+0.25*(1-col{q}));  whisker(ax,q,m(q),s(q));
            text(q,75,sprintf('%+.1f',m(q)-CLIM(j)),'Parent',ax,'FontSize',7,'HorizontalAlignment','center');
        end
        plot(ax,[0.4 4.6],CLIM(j)*[1 1],'-','Color',GR,'LineWidth',1.0);
        set(ax,'XLim',[0.4 4.6],'XTick',1:4,'XTickLabel',{'1','2','3','4'},'YLim',[0 80],'YTick',0:20:80);
        xlabel(ax,'Criterion');
        MN(:,j) = m;  SD(:,j) = s;  ns(j) = sum(isfinite(A(:,2)));
    end
    open_table(G,'FIGURE S1   FigS1_MLD_Method_Comparison.png');  cn = {'dT 0.2 C','dsigma 0.03 (paper)','dsigma 0.125','dT 0.5 C'};
    for q = 1:4, table_row(G,['mean depth (m), ' cn{q}],'%.1f',MN(q,:)); end
    for q = 1:4, table_row(G,['standard deviation (m), ' cn{q}],'%.1f',SD(q,:)); end
    for q = 1:4, table_row(G,['minus climatology (m), ' cn{q}],'%+.1f',MN(q,:)-CLIM); end
    table_row(G,'Argo climatology (m)','%.0f',CLIM);  table_row(G,'timesteps','%d',ns);
    row_labels(fig,C,{'Depth (m)','Mean depth (m)'});
    key_strip(fig,0.12,{'line',col{1},sty{1},wd(1),'',['1  ' lb{1} ' ' char(176) 'C']; 'line',col{2},sty{2},wd(2),'',['2  ' lb{2} ' kg m^{-3} (paper)']; ...
        'line',GR,'-',1.0,'','Argo climatology'; 'line',col{3},sty{3},wd(3),'',['3  ' lb{3} ' kg m^{-3}']; ...
        'line',col{4},sty{4},wd(4),'',['4  ' lb{4} ' ' char(176) 'C']},3,G);
    finish(fig,G,'FigS1_MLD_Method_Comparison.png');
end

%% FIGURE S2: HYCOM against Argo
function figS2(G,~)
    V = read_argo(G.argo,G.storm);  A = load(find_file(G,'ARGO_DENSITY.mat'));
    k = [find(strcmp(A.COLS,'MLDa')) find(strcmp(A.COLS,'MLDh'))];
    for j = 1:4, V.(G.storm{j}){3} = A.R.(G.storm{j})(:,k); end   % density mixed layer, 0.03 kg m-3 from 10 m
    W = 18.3;  h = 3.55;  right = 0.25;  H = 1.55+3*h+2*1.75+1.75;  y = H-1.55-h-(0:2)*(h+1.75);
    fig = new_figure(W,H);  C = col_layout(W,y,[h h h],right);
    nm = {'temperature','salinity','mixed layer'};
    un = {[char(176) 'C'],'psu','m'};  fm = {'bias %+.2f, RMSE %.2f','bias %+.2f, RMSE %.2f','bias %+.1f, RMSE %.1f'};
    X = zeros(12,4);
    lim = zeros(3,2);
    for i = 1:3
        a = [];  for j = 1:4, q = V.(G.storm{j}){i};  a = [a; q(isfinite(sum(q,2)),:)]; end
        st = [1 1 10];  lim(i,:) = [floor(min(a(:))/st(i))*st(i) ceil(max(a(:))/st(i))*st(i)];
    end
    lim(3,1) = 0;
    for j = 1:4
        for i = 1:3
            q = V.(G.storm{j}){i};  q = q(isfinite(sum(q,2)),:);  ax = cell_axes(fig,C,i,j);
            plot(ax,q(:,1),q(:,2),G.mk{j},'MarkerSize',2.6,'MarkerFaceColor',G.tc(j,:),'MarkerEdgeColor',0.55*G.tc(j,:),'LineWidth',0.25);
            plot(ax,lim(i,:),lim(i,:),'k--','LineWidth',0.8);
            r = corrcoef(q(:,1),q(:,2));  e = q(:,2)-q(:,1);  s = [mean(e) sqrt(mean(e.^2)) r(1,2)];
            pad = 0.03*diff(lim(i,:));  tk = nice_step(lim(i,:));
            set(ax,'XLim',lim(i,:)+[-pad pad],'YLim',lim(i,:)+[-pad pad],'XTick',tk,'YTick',tk);
            note(ax,{sprintf(fm{i},s(1:2)),sprintf('r %.2f, n %d',s(3),size(q,1))});
            xlabel(ax,sprintf('Argo %s (%s)',nm{i},un{i}));  if j == 1, ylabel(ax,sprintf('HYCOM %s (%s)',nm{i},un{i})); else, set(ax,'YTickLabel',[]); end
            if i == 1, head(ax,G.name{j},0.80); end
            if j == 1, letter(ax,char('a'+i-1),-1.2,0.07); end
            X(4*i-3:4*i,j) = [s size(q,1)];
        end
    end
    open_table(G,'FIGURE S2   FigS2_HYCOM_Argo_Validation.png   (bias is HYCOM minus Argo)');  cn = {'(a) temperature at 5 m (C)','(b) salinity at 5 m (psu)','(c) mixed layer (m)'};
    for i = 1:3
        table_row(G,[cn{i} ', bias'],'%+.2f',X(4*i-3,:));  table_row(G,[cn{i} ', RMSE'],'%.2f',X(4*i-2,:));
        table_row(G,[cn{i} ', r'],'%.2f',X(4*i-1,:));  table_row(G,[cn{i} ', pairs'],'%d',X(4*i,:));
    end
    key = {};  for j = 1:4, key(end+1,:) = {'marker',G.tc(j,:),'',3.5,G.mk{j},G.name{j}}; end
    key(end+1,:) = {'line',[0 0 0],'--',0.8,'','1:1'};
    key_strip(fig,0.10,key,5,G);
    finish(fig,G,'FigS2_HYCOM_Argo_Validation.png');
end

function tk = nice_step(l)
    s = [1 2 5 10 20 25 50];  k = find(diff(l)./s <= 6,1);  tk = ceil(l(1)/s(k))*s(k):s(k):l(2);
end

function V = read_argo(f,storm)
% reads all_qc.txt, one block per storm
    if ~exist(f,'file'), error('missing %s',f); end
    B = strsplit(fileread(f),'HYCOM vs ARGO FULL VALIDATION REPORT');  V = struct();
    for b = 2:numel(B)
        n = regexp(B{b},'Cyclone\s+(\w+)','tokens','once');  i = strfind(B{b},'PER-PROFILE COLOCATION TABLE');
        if isempty(n) || isempty(i), continue; end
        s = B{b}(i(1):end);  i = strfind(s,'----');  if isempty(i), continue; end
        s = s(i(1):end);  i = strfind(s,'OUTPUT FILES');  if ~isempty(i), s = s(1:i(1)-1); end
        L = strsplit(s,char(10));  A = [];
        for k = 1:numel(L)
            c = strsplit(strtrim(L{k}));
            if numel(c) < 12 || ~isfinite(str2double(c{1})), continue; end
            A(end+1,:) = str2double(c(7:12));
        end
        if ~isempty(A), V.(upper(n{1})) = {A(:,1:2),A(:,3:4),A(:,5:6)}; end
    end
    for j = 1:4, if ~isfield(V,storm{j}), error('no table for %s in %s',storm{j},f); end, end
end

%% FIGURE S3: rotary spectra with depth
function figS3(G,~)
    Q = load(find_file(G,'ROTARY_CELLS.mat'));  nu = double(Q.NU(:));  lev = double(Q.LEVELS(:));  w = nu >= 0.5 & nu <= 2;
    W = 18.3;  h = [2.9 2.6];  H = 0.75+2.9+1.25+2.6+1.55+3.4+2.45;  y = [H-0.75-2.9, H-0.75-2.9-1.25-2.6];
    fig = new_figure(W,H);  C = col_layout(W,y,h,0.25);  yc = 2.45;
    p1 = place(fig,C.x(1),yc,7.6,3.4);  p2 = place(fig,W-0.25-7.6,yc,7.6,3.4);
    dl = [0 100 200 300];  dc = {[11 31 58]/255,[47 109 176]/255,[79 163 165]/255,[217 115 13]/255};  ds = {'-','--','-.',':'};
    plot(p1,[1 1],[-12 312],'k-','LineWidth',0.6);
    X = zeros(numel(lev),4,3);
    for j = 1:4
        R = Q.R.(G.storm{j});  A = lev_first(R.CWA,nu);
        ax = cell_axes(fig,C,1,j);  yl = [3e-5 0.7];
        fill([0.7 1.5 1.5 0.7],yl([1 1 2 2]),0.93*[1 1 1],'Parent',ax,'EdgeColor','none');  plot(ax,[1 1],yl,'k-','LineWidth',0.6);
        plot(ax,nu,pick(R.CWB,nu),':','Color',0.45*[1 1 1],'LineWidth',1.1);
        plot(ax,nu,pick(R.CCB,nu),'-.','Color',[190 150 110]/255,'LineWidth',0.9);
        plot(ax,nu,pick(R.CCA,nu),'--','Color',G.OR,'LineWidth',1.2);  plot(ax,nu,A(:,1),'-','Color',G.BL,'LineWidth',1.6);
        set(ax,'YScale','log','YLim',yl,'YTick',[1e-4 1e-3 1e-2 1e-1],'XLim',[0.1 3],'XTick',1:3,'YMinorTick','off');  dress(ax);
        xlabel(ax,'Frequency / local {\itf}');  head(ax,G.name{j},0.12);
        a2 = cell_axes(fig,C,2,j);  plot(a2,[1 1],[0 1.05],'k-','LineWidth',0.6);
        for q = 1:4
            k = find(lev == dl(q));  s = A(:,k);  plot(a2,nu,s/max(s(w)),ds{q},'Color',dc{q},'LineWidth',1.3);
        end
        set(a2,'XLim',[0.6 1.6],'XTick',0.75:0.25:1.5,'YLim',[0 1.05],'YTick',0:0.5:1);  xlabel(a2,'Frequency / local {\itf}');
        if j > 1, set(ax,'YTickLabel',[]);  set(a2,'YTickLabel',[]); end
        nw = nu(w);  pk = zeros(size(lev));  for k = 1:numel(lev), [~,i] = max(A(w,k));  pk(k) = nw(i); end
        a = double(R.RCA(:));  b = double(R.RCB(:));
        plot(p1,pk,lev,['-' G.mk{j}],'Color',G.tc(j,:),'LineWidth',1.2,'MarkerSize',4.5,'MarkerFaceColor',G.tc(j,:),'MarkerEdgeColor',G.tc(j,:));
        plot(p2,b,lev,[':' G.mk{j}],'Color',G.tc(j,:),'LineWidth',1.0,'MarkerSize',4.5,'MarkerFaceColor','w','MarkerEdgeColor',G.tc(j,:));
        plot(p2,a,lev,['-' G.mk{j}],'Color',G.tc(j,:),'LineWidth',1.2,'MarkerSize',4.5,'MarkerFaceColor',G.tc(j,:),'MarkerEdgeColor',G.tc(j,:));
        X(:,j,1) = pk;  X(:,j,2) = a;  X(:,j,3) = b;
    end
    open_table(G,'FIGURE S3   FigS3_Rotary_Spectra_Detail.png');  cn = {'(c) clockwise peak / f','(d) rotary coefficient after','(d) rotary coefficient before'};
    for q = 1:3, for k = 1:numel(lev), table_row(G,sprintf('%s, %d m',cn{q},lev(k)),'%.2f',X(k,:,q)); end, end
    set(p1,'YDir','reverse','YLim',[-12 312],'YTick',lev,'XLim',[0.95 1.16],'XTick',0.95:0.05:1.15);  dress(p1);
    set(p2,'YDir','reverse','YLim',[-12 312],'YTick',lev,'XLim',[0.52 1.01],'XTick',0.6:0.1:1);  dress(p2);
    xlabel(p1,'Clockwise peak frequency / local {\itf}');  ylabel(p1,'Depth (m)');  letter(p1,'c',-1.2,0.07);
    xlabel(p2,'Rotary coefficient, 0.7{\itf} to 1.5{\itf}');  ylabel(p2,'Depth (m)');  letter(p2,'d',-1.2,0.07);
    row_labels(fig,C,{'Surface power (m^2 s^{-2})','Clockwise / maximum'});
    key = {'line',G.BL,'-',1.6,'','Clockwise, after (a)'; 'line',G.OR,'--',1.2,'','Counter-clockwise, after (a)'; ...
        'line',0.45*[1 1 1],':',1.1,'','Clockwise, before (a)'; 'line',[190 150 110]/255,'-.',0.9,'','Counter-clockwise, before (a)'; ...
        'line',dc{1},ds{1},1.3,'','Surface (b)'; 'line',dc{2},ds{2},1.3,'','100 m (b)'; 'line',dc{3},ds{3},1.3,'','200 m (b)'; 'line',dc{4},ds{4},1.3,'','300 m (b)'};
    for j = 1:4, key(end+1,:) = {'mline',G.tc(j,:),'-',1.2,G.mk{j},[G.name{j} ' (c, d)']}; end
    key_strip(fig,0.10,key,4,G);
    finish(fig,G,'FigS3_Rotary_Spectra_Detail.png');
end

function A = lev_first(A,nu)
    A = double(A);  if size(A,1) ~= numel(nu), A = A.'; end   % frequency x level
end

%% FIGURE S4: pumping along the tracks
function figS4(G,~)
    Q = load(find_file(G,'PUMPING_TRACK.mat'));  GAP = 4;   % "before" ends this many days ahead of the TC
    W = 18.3;  h = [4.2 2.9];  H = 1.2+4.2+1.95+2.9+1.55+0.1;  y = [H-1.2-4.2, H-1.2-4.2-1.95-2.9];
    fig = new_figure(W,H);  C = col_layout(W,y,h,0.25);  ALL = [];  BEF = [];  SH = [];
    X = zeros(10,4);  Y = cell(1,4);  Z = Y;
    for j = 1:4
        P = Q.P.(G.storm{j});  R = double(P.RES);  z = double(P.z(:));  o = find(R(:,1) > 0);  n = numel(o);  F = nan(numel(z),n);  B = F;
        for i = 1:n
            q = P.FT{o(i)};  t = double(q.t(:));  f = 1e3*double(q.F);  if size(f,2) ~= numel(t), f = f.'; end
            F(:,i) = mean(f(:,t >= 0 & t <= R(o(i),5)*86400+1),2);
            B(:,i) = mean(f(:,t <= max(-GAP*86400,t(1)+3*86400)),2);
        end
        ax = cell_axes(fig,C,1,j);  c = G.tc(j,:);  k = z >= 20 & z <= 600;
        plot(ax,[0 0],[0 600],'k-','LineWidth',0.6);
        plot(ax,F(k,:),z(k),'-','Color',c+0.55*(1-c),'LineWidth',0.8);
        mb = row_mean(B);  ma = row_mean(F);
        plot(ax,mb(k),z(k),'--','Color',0.35*[1 1 1],'LineWidth',1.2);  plot(ax,ma(k),z(k),'-','Color',c*0.85,'LineWidth',2.0);
        x = min(min(F(k,:)));  st = 5;  if x < -15, st = 10; elseif x > -5, st = 1; end
        if j == 4, x = min(x,-2);  end
        set(ax,'YDir','reverse','YLim',[0 600],'YTick',0:100:600,'XLim',[floor(x/st)*st max(ceil(max(max(F(k,:)))/st)*st,st/2)]);
        xl = get(ax,'XLim');  set(ax,'XTick',ceil(xl(1)/st)*st:st:xl(2));
        xlabel(ax,'Energy flux (mW m^{-2})');  head(ax,G.name{j},0.55);
        k2 = find(z == 200);  note(ax,sprintf('200 m: mean %.1f, down %d of %d',ma(k2),sum(F(k2,:) < 0),n));
        a2 = cell_axes(fig,C,2,j);  s = 100*R(o,16);
        for i = 1:n, bar_at(a2,i,s(i),0.66,c+0.25*(1-c)); end
        plot(a2,[0.3 n+0.7],[50 50],'k--','LineWidth',0.8);
        set(a2,'XLim',[0.3 n+0.7],'XTick',1:n,'XTickLabel',one_line(1:n),'YLim',[0 100],'YTick',0:25:100);  xlabel(a2,'Disk along the track');
        note(a2,sprintf('median %.0f%%',median(s)));
        if j > 1, set(ax,'YTickLabel',[]);  set(a2,'YTickLabel',[]); end
        id = [find(z == 100) k2 find(z == 300) find(z == 500)];
        X(:,j) = [ma(id); mb(id); median(s); n];  Y{j} = sprintf('%d of %d',sum(F(k2,:) < 0),n);  Z{j} = s(:).';
        ALL = [ALL F(id,:)];  BEF = [BEF B(id,:)];  SH = [SH; s];
    end
    open_table(G,'FIGURE S4   FigS4_Pumping_Along_Tracks.png   (flux in mW m-2, negative is downward)');  dz = [100 200 300 500];
    for q = 1:4, table_row(G,sprintf('(a) mean flux after the TC, %d m',dz(q)),'%.2f',X(q,:)); end
    for q = 1:4, table_row(G,sprintf('(a) mean flux before the TC, %d m',dz(q)),'%+.2f',X(4+q,:)); end
    table_row(G,'(a) disks with downward flux at 200 m','',Y);  table_row(G,'(b) median share travelling down (%)','%.0f',X(9,:));
    say(G,'all disks: flux after %s at 100, 200, 300, 500 m, before %s\n',sprintf('%.2f ',row_mean(ALL)),sprintf('%+.2f ',row_mean(BEF)));
    say(G,'all disks: downward at 200 m in %d of %d, median share travelling down %.0f%%, range %.0f to %.0f%%\n',sum(ALL(2,:) < 0),size(ALL,2),median(SH),min(SH),max(SH));
    for j = 1:4, say(G,'(b) %-8s share of each disk (%%): %s\n',G.storm{j},sprintf('%.0f ',Z{j})); end
    row_labels(fig,C,{'Depth (m)','Travelling down (%)'});
    key_strip(fig,0.12,{'line',0.62*[1 1 1],'-',0.8,'','One disk, after the TC'; 'line',0.25*[1 1 1],'-',2.0,'','Mean of the disks, after'; ...
        'line',0.35*[1 1 1],'--',1.2,'','Mean of the disks, before'},3,G);
    finish(fig,G,'FigS4_Pumping_Along_Tracks.png');
end

function l = one_line(x)
% every second label where there are many, so that MATLAB does not turn them
    l = cell(1,numel(x));  for i = 1:numel(x), l{i} = '';  if numel(x) < 7 || mod(i,2) == 1, l{i} = sprintf('%d',x(i)); end, end
end

function m = row_mean(A)
    m = nan(size(A,1),1);  for i = 1:size(A,1), x = A(i,isfinite(A(i,:)));  if ~isempty(x), m(i) = mean(x); end, end
end

%% FIGURE S5: profiles at the energy peak
function figS5(G,D)
    W = 18.3;  h = [3.5 3.5 3.5];  g = 1.65;  H = 1.2+3*3.5+2*g+2.3;  y = H-1.2-3.5-(0:2)*(3.5+g);
    fig = new_figure(W,H);  C = col_layout(W,y,h,0.25);  RC = [194 59 34]/255;  OL = [27 127 75]/255;  YL = [217 115 13]/255;
    X = zeros(6,4);  Y = cell(1,4);
    for j = 1:4
        S = D.(G.storm{j});  z = S.z(:);  zm = 0.5*(z(2:end)+z(1:end-1));  [pk,k] = max(S.NIKE_coherent_Jm2);  M = S.MLD_m(k);
        c = S.NIKE_coherent_z_save(k,:).';  w = S.NIKE_broadband_z_save(k,:).';  N = S.N2_save(k,:).';  Q = S.S2_save(k,:).';
        low = Q > 1.1e-7 & N > 0 & N./Q < 0.25 & zm <= 300;  u = sqrt(2*max(c,0)/1025);  o = isfinite(c);
        a1 = cell_axes(fig,C,1,j);  fill([zeros(sum(o),1); flipud(u(o))],[z(o); flipud(z(o))],G.BL,'Parent',a1,'EdgeColor','none','FaceAlpha',0.2);
        plot(a1,u,z,'-','Color',G.BL,'LineWidth',1.4);  set(a1,'XLim',[0 0.9],'XTick',0:0.3:0.9);  xlabel(a1,'Speed (m s^{-1})');
        head(a1,G.name{j},0.55);  note(a1,datestr(S.t(k),'dd mmm HH:MM'));
        a2 = cell_axes(fig,C,2,j);  fill([zeros(sum(o),1); flipud(c(o))]/1e3,[z(o); flipud(z(o))],G.PU,'Parent',a2,'EdgeColor','none','FaceAlpha',0.25);
        plot(a2,c/1e3,z,'-','Color',G.PU,'LineWidth',1.4);  plot(a2,w/1e3,z,'--','Color',OL,'LineWidth',1.3);
        set(a2,'XLim',[0 0.7],'XTick',0:0.2:0.6);  xlabel(a2,'Energy (kJ m^{-3})');  note(a2,sprintf('column %.1f kJ m^{-2}',pk/1e3));
        a3 = cell_axes(fig,C,3,j);  xl = [1e-7 1e-2];
        ed = [z(1:end-1) z(2:end)];  for q = find(low).', fill(xl([1 2 2 1]),ed(q,[1 1 2 2]),0.88*[1 1 1],'Parent',a3,'EdgeColor','none'); end
        N(N <= 0) = NaN;  Q(Q <= 1.1e-7) = NaN;
        plot(a3,N,zm,'-','Color',G.BL,'LineWidth',1.4);  plot(a3,Q,zm,'--','Color',RC,'LineWidth',1.3);
        set(a3,'XScale','log','XLim',xl,'XTick',[1e-7 1e-5 1e-3],'XMinorTick','off');  xlabel(a3,'{\itN}^2, {\itS}^2 (s^{-2})');
        A = {a1,a2,a3};
        for i = 1:3
            plot(A{i},get(A{i},'XLim'),[M M],'--','Color',YL,'LineWidth',1.2);  set(A{i},'YDir','reverse','YLim',[0 300],'YTick',0:100:300);
            dress(A{i});  if j > 1, set(A{i},'YTickLabel',[]); end
        end
        X(:,j) = [pk/1e3 M u(1) c(1) w(1) sum(low)];  Y{j} = datestr(S.t(k),'dd mmm HH:MM');
    end
    open_table(G,'FIGURE S5   FigS5_Vertical_Profile_Snapshots.png   (timestep of the peak coherent NIKE)');  table_row(G,'time','',Y);
    table_row(G,'column coherent NIKE (kJ m-2)','%.2f',X(1,:));  table_row(G,'ML depth (m)','%.1f',X(2,:));  table_row(G,'(a) speed at the surface (m s-1)','%.2f',X(3,:));
    table_row(G,'(b) coherent NIKE at the surface (J m-3)','%.0f',X(4,:));  table_row(G,'(b) windowed energy, surface (J m-3)','%.0f',X(5,:));
    table_row(G,'(c) levels with Ri < 0.25 above 300 m','%d',X(6,:));
    row_labels(fig,C,{'Depth (m)','Depth (m)','Depth (m)'});
    key_strip(fig,0.10,{'line',G.PU,'-',1.4,'','Coherent NIKE (b)'; 'line',OL,'--',1.3,'','Windowed energy (b)'; 'line',YL,'--',1.2,'','Mixed-layer depth'; ...
        'line',G.BL,'-',1.4,'','{\itN}^2 (c)'; 'line',RC,'--',1.3,'','{\itS}^2 (c)'; 'patch',0.88*[1 1 1],'',1,'','{\itRi} < 0.25 (c)'},3,G);
    finish(fig,G,'FigS5_Vertical_Profile_Snapshots.png');
end

%% FIGURE S6: right and left with depth
function figS6(G,D)
    [fig,C] = grid_figure(18.3,[2.95 2.95],1.5,1.75);  nm = {'right','left'};
    X = zeros(4,4);
    for j = 1:4
        S = D.(G.storm{j});  t = S.t;  z = S.z(:);  M = S.MLD_m(:);  q = nan(2,2);
        for i = 1:2
            A = S.(['NIKE_coherent_z_' nm{i}]);  ax = cell_axes(fig,C,i,j);
            depth_time(ax,t,z,A,~(A > 0),[0.1 300],true,G.inferno,300);  white_line(ax,t,M);
            date_axis(ax,t,G.step(j),i == 2,G.cal{j});  if j > 1, set(ax,'YTickLabel',[]); end
            if i == 1, head(ax,G.name{j},0.12); end
            u = nan(numel(M),2);
            for k = 1:numel(M)
                if isfinite(M(k)), u(k,:) = [nmean(A(k,z <= M(k))) nmean(A(k,z > M(k) & z <= 200))]; end
            end
            q(i,:) = [nmean(u(:,1)) nmean(u(:,2))];
        end
        X(:,j) = [q(1,1) q(2,1) q(1,2) q(2,2)];
    end
    open_table(G,'FIGURE S6   FigS6_RL_Depth_Resolved.png   (mean coherent energy density, J m-3)');
    table_row(G,'within the ML, right','%.1f',X(1,:));  table_row(G,'within the ML, left','%.1f',X(2,:));  table_row(G,'within the ML, right / left','%.2f',X(1,:)./X(2,:));
    table_row(G,'ML base to 200 m, right','%.2f',X(3,:));  table_row(G,'ML base to 200 m, left','%.2f',X(4,:));  table_row(G,'ML base to 200 m, right / left','%.2f',X(3,:)./X(4,:));
    row_labels(fig,C,{'Right: depth (m)','Left: depth (m)'});
    tk = [0.1 1 10 100];  colour_bar(fig,[18.3-1.6 C.y(2) 0.28 C.y(1)+C.h(1)-C.y(2)],G.inferno,log10(tk/0.1)/log10(3000),{'0.1','1','10','100'},'Coherent NIKE (J m^{-3})',false,G);
    key_strip(fig,0.12,{'wline',[1 1 1],'-',1.6,'','Mixed-layer depth'; 'patch',G.nodata,'',1,'','No data'},2,G);
    finish(fig,G,'FigS6_RL_Depth_Resolved.png');
end

%% FIGURE S7: sampling radius
function figS7(G,~)
    Q = load(find_file(G,'RADIUS_SENSITIVITY_V21.mat'));  [rad,o] = sort(double(Q.RAD(:)));
    W = 18.3;  h = 3.6;  H = h+0.65+2.35;  fig = new_figure(W,H);  C = col_layout(W,2.35,h,0.25);
    lb = {'Peak energy (kJ m^{-2})','Below mixed layer (%)','Below 200 m (%)','Right / left'};
    open_table(G,'FIGURE S7   FigS7_RNI_Sensitivity.png');  tn = {'(a) peak energy (kJ m-2)','(b) below the ML (%)','(c) below 200 m (%)','(d) right / left'};  en = {'fit','band'};
    for q = 1:4
        ax = cell_axes(fig,C,1,q);  if q == 4, plot(ax,[85 215],[1 1],'k-','LineWidth',0.6); end
        top = 0;  X = zeros(3,4,2);
        for j = 1:4
            S = double(Q.Q.(G.storm{j}).SUM);  c = G.tc(j,:);  b = S(o,2,q);  f = S(o,1,q);  top = max([top; b; f]);
            plot(ax,rad,f,[':' G.mk{j}],'Color',c,'LineWidth',1.0,'MarkerSize',4.5,'MarkerFaceColor','w','MarkerEdgeColor',c);
            plot(ax,rad,b,['-' G.mk{j}],'Color',c,'LineWidth',1.3,'MarkerSize',4.5,'MarkerFaceColor',c,'MarkerEdgeColor',c);
            X(:,j,1) = f;  X(:,j,2) = b;
        end
        for e = [2 1], for k = 1:3, table_row(G,sprintf('%s, %s, %d km',tn{q},en{e},rad(k)),'%.2f',X(k,:,e)); end, end
        set(ax,'XLim',[85 215],'XTick',rad,'YLim',[0 1.08*top]);  xlabel(ax,'Radius (km)');  ylabel(ax,lb{q});  dress(ax);
        letter(ax,char('a'+q-1),-0.9,0.07);
    end
    key = {};  for j = 1:4, key(end+1,:) = {'marker',G.tc(j,:),'',4.5,G.mk{j},G.name{j}}; end
    key(end+1,:) = {'mline',[0 0 0],'-',1.3,'o','Band-passed'};  key(end+1,:) = {'oline',[0 0 0],':',1.0,'o','Fit at {\itf}'};
    key_strip(fig,0.12,key,4,G);
    finish(fig,G,'FigS7_RNI_Sensitivity.png');
end

%% FIGURE S8: stratification and shear
function figS8(G,D)
    W = 18.3;  h = 3.4;  H = h+1.2+1.75;  fig = new_figure(W,H);  C = col_layout(W,1.75,h,1.75);
    e = linspace(-7,-3,41);  mid = 0.5*(e(1:40)+e(2:41));  RC = [194 59 34]/255;  RI = [0.25 0.5 1];  rc = {RC,G.PU,[0 0 0]};  rs = {'--','-.',':'};
    X = zeros(5,4);
    for j = 1:4
        S = D.(G.storm{j});  N = S.N2_save(:);  Q = S.S2_save(:);  o = isfinite(N) & isfinite(Q) & N > 1e-8 & Q > 1.1e-7;
        x = log10(N(o));  y = log10(Q(o));  p = 100*mean(N(o)./Q(o) < 0.25);
        a = floor((x+7)/0.1+1e-9)+1;  b = floor((y+7)/0.1+1e-9)+1;  in = a >= 1 & a <= 40 & b >= 1 & b <= 40;
        F = accumarray([b(in) a(in)],1,[40 40]);  F(F == 0) = NaN;
        ax = cell_axes(fig,C,1,j);  image(ax,mid([1 end]),mid([1 end]),to_rgb(log10(F),G.viridis,[0 log10(30)],[1 1 1]));  set(ax,'YDir','normal');
        for q = 1:3, plot(ax,[-7 -3],[-7 -3]-log10(RI(q)),rs{q},'Color',rc{q},'LineWidth',1.2); end
        set(ax,'XLim',[-7 -3],'YLim',[-7 -3],'XTick',-6:-4,'YTick',-7:-3);  dress(ax);
        xlabel(ax,'log_{10} {\itN}^2 (s^{-2})');  head(ax,G.name{j},0.55);  note(ax,sprintf('{\\itRi} < 0.25: %.1f%%',p));
        if j == 1, ylabel(ax,'log_{10} {\itS}^2 (s^{-2})'); else, set(ax,'YTickLabel',[]); end
        letter(ax,char('a'+j-1),-1.2*(j == 1)-0.1*(j > 1),0.55);
        X(:,j) = [sum(o) p 100*mean(N(o)./Q(o) < 0.5) 100*mean(N(o)./Q(o) < 1) sum(~in)];
    end
    open_table(G,'FIGURE S8   FigS8_PhaseSpace_N2_S2.png');  table_row(G,'depth-time cells','%d',X(1,:));
    table_row(G,'cells with Ri < 0.25 (%)','%.1f',X(2,:));  table_row(G,'cells with Ri < 0.50 (%)','%.1f',X(3,:));  table_row(G,'cells with Ri < 1.00 (%)','%.1f',X(4,:));
    table_row(G,'cells outside the axes','%d',X(5,:));
    tk = [1 3 10 30];  colour_bar(fig,[W-1.6 1.75 0.28 h],G.viridis,log10(tk)/log10(30),{'1','3','10','30'},'Cells per bin',false,G);
    key_strip(fig,0.12,{'line',rc{1},rs{1},1.2,'','{\itRi} = 0.25'; 'line',rc{2},rs{2},1.2,'','{\itRi} = 0.50'; 'line',rc{3},rs{3},1.2,'','{\itRi} = 1.00'},3,G);
    finish(fig,G,'FigS8_PhaseSpace_N2_S2.png');
end

%% FIGURE S10: summary
function figS10(G,D)
    R = load(find_file(G,'ROTARY_CELLS.mat'));  U = load(find_file(G,'RMAX_WDR.mat'));  Y = zeros(4,5);
    for j = 1:4
        S = D.(G.storm{j});  f = split_ml(S.NIKE_coherent_z_save,S.z,S.MLD_m);  w = nan(numel(S.t),1);
        for i = 1:numel(w), w(i) = layer(S.NIKE_broadband_z_save(i,:).',S.z,0,700); end
        o = isfinite(sum(f,2)) & sum(f,2) > 0;  p = S.phase_tau_uI_deg;  p = p(isfinite(p));
        Y(j,:) = [nmedian(S.Asymmetry_Ratio) double(R.R.(G.storm{j}).RCA(1)) nmedian(double(U.OUT.(G.storm{j}).S(:))) mean(f(o,2)./w(o)) 100*mean(abs(p) < 45)];
    end
    lb = {{'Median right / left','energy ratio'},{'Rotary coefficient,','surface'},{'Median resonance','parameter {\itS}'}, ...
        {'Penetration','ratio {\itP}'},{'Aligned steps,',['|\Delta\phi| < 45' char(176) ' (%)']}};
    BD = [1.5 3; NaN NaN; 0.7 1.3; NaN NaN; NaN NaN];  fm = {'%.2f','%.2f','%.2f','%.2f','%.0f'};  GB = [207 232 207]/255;
    W = 18.3;  h = 3.3;  H = h+1.35+1.45;  fig = new_figure(W,H);  g = 0.95;  w = (W-0.95-0.2-4*g)/5;
    for q = 1:5
        ax = place(fig,0.95+(q-1)*(w+g),1.45,w,h);  y = Y(:,q);
        if isfinite(BD(q,1)), fill([0.4 4.6 4.6 0.4],BD(q,[1 1 2 2]),GB,'Parent',ax,'EdgeColor','none'); end
        for j = 1:4
            c = G.tc(j,:);  bar_at(ax,j,y(j),0.62,c+0.2*(1-c));
        end
        top = 1.13*max([y; BD(q,2)]);
        for j = 1:4, text(j,y(j)+0.012*top,sprintf(fm{q},y(j)),'Parent',ax,'FontSize',7,'HorizontalAlignment','center','VerticalAlignment','bottom'); end
        set(ax,'XLim',[0.4 4.6],'XTick',1:4,'XTickLabel',{'K','A','F','T'},'YLim',[0 top]);  dress(ax);
        put(ax,w/2,h+0.15,lb{q},'FontSize',7.5,'HorizontalAlignment','center','VerticalAlignment','bottom');  letter(ax,char('a'+q-1),-0.8,0.45);
    end
    open_table(G,'FIGURE S10   FigS10_Cross_Storm_Summary.png');  tn = {'(a) right / left, median','(b) rotary coefficient, surface','(c) S, median','(d) penetration ratio P','(e) steps aligned (%)'};  tf = {'%.2f','%.2f','%.2f','%.3f','%.1f'};
    for q = 1:5, table_row(G,tn{q},tf{q},Y(:,q)); end
    key = {};  nk = {'K  ','A  ','F  ','T  '};
    for j = 1:4, c = G.tc(j,:);  key(end+1,:) = {'patch',c+0.2*(1-c),'',1,'',[nk{j} G.name{j}]}; end
    key(end+1,:) = {'patch',GB,'',1,'','Range given in the caption'};
    key_strip(fig,0.12,key,5,G);
    finish(fig,G,'FigS10_Cross_Storm_Summary.png');
end

%% FIGURE S11: stress and growth of energy
function figS11(G,D)
    W = 18.3;  h = 3.5;  H = h+1.2+1.9;  fig = new_figure(W,H);  C = col_layout(W,1.9,h,1.6);  C.gap = 0.72;
    C.w = (W-1.35-1.75-3*C.gap)/4;  C.x = 1.35+(0:3)*(C.w+C.gap);  GN = [27 127 75]/255;  RC = [194 59 34]/255;  mx = 10;
    X = zeros(8,4);  T = cell(2,4);
    for j = 1:4
        S = D.(G.storm{j});  x = S.WindStress_Nm2;  y = S.dNIKE_dt_Wm2;  o = isfinite(x) & isfinite(y);  d = S.t-S.t(1);  x = x(o);  y = y(o);  d = d(o);
        r = corrcoef(x,y);  ax = cell_axes(fig,C,1,j);  xl = [0 1.07*max(x)];  plot(ax,xl,[0 0],'k-','LineWidth',0.5);
        plot(ax,x,y,'-','Color',0.62*[1 1 1],'LineWidth',0.8);
        for k = 1:numel(x)
            c = G.viridis(min(256,1+round(255*d(k)/mx)),:);  plot(ax,x(k),y(k),'o','MarkerSize',3.4,'MarkerFaceColor',c,'MarkerEdgeColor',[0.1 0.1 0.1],'LineWidth',0.3);
        end
        plot(ax,x(1),y(1),'o','MarkerSize',7.5,'MarkerFaceColor','none','MarkerEdgeColor',GN,'LineWidth',1.6);
        plot(ax,x(end),y(end),'s','MarkerSize',7.5,'MarkerFaceColor','none','MarkerEdgeColor',RC,'LineWidth',1.6);
        set(ax,'XLim',xl,'YLim',[min(y) max(y)]+0.07*(max(y)-min(y))*[-1 1]);  dress(ax);
        xlabel(ax,'Wind stress (N m^{-2})');  head(ax,G.name{j},0.55);  note(ax,sprintf('correlation %+.2f',r(1,2)));
        if j == 1, ylabel(ax,'Energy growth (W m^{-2})'); end
        letter(ax,char('a'+j-1),-1.2*(j == 1)-0.45*(j > 1),0.55);
        [~,k] = max(x);  bf = (1:numel(x)).' < k;  X(:,j) = [r(1,2) numel(x) max(y) min(y) 100*mean(y(bf) > 0) 100*mean(y(~bf) > 0) 0 max(x)];
        [~,k1] = max(S.WindStress_Nm2);  [~,k2] = max(S.NIKE_broadband_Jm2);  X(7,j) = 24*(S.t(k2)-S.t(k1));  T(:,j) = {datestr(S.t(k1),'dd mmm HH:MM'); datestr(S.t(k2),'dd mmm HH:MM')};
    end
    open_table(G,'FIGURE S11   FigS11_Hysteresis.png');  table_row(G,'correlation','%+.2f',X(1,:));  table_row(G,'timesteps','%d',X(2,:));  table_row(G,'largest growth (W m-2)','%+.3f',X(3,:));
    table_row(G,'largest decrease (W m-2)','%+.3f',X(4,:));  table_row(G,'largest stress (N m-2)','%.3f',X(8,:));  table_row(G,'time of the largest stress','',T(1,:));  table_row(G,'time of the largest windowed energy','',T(2,:));
    table_row(G,'energy maximum after stress maximum (h)','%+.0f',X(7,:));  table_row(G,'steps with growth before stress max. (%)','%.0f',X(5,:));  table_row(G,'steps with growth after stress max. (%)','%.0f',X(6,:));
    colour_bar(fig,[W-1.35 1.9 0.28 h],G.viridis,0:0.2:1,{'0','2','4','6','8','10'},'Day of record',false,G);
    key_strip(fig,0.12,{'omark',GN,'',7,'o','Start of the record'; 'omark',RC,'',7,'s','End of the record'},2,G);
    finish(fig,G,'FigS11_Hysteresis.png');
end

%% FIGURE S12: wind stress fields
function figS12(G,~)
    A = load(find_file(G,'EXACT_WIND_WORK_v2.mat'));  B = load(find_file(G,'HYCOM_OWN_STRESS.mat'));
    W = 18.3;  h = [2.9 2.9];  H = 0.75+2.9+0.85+2.9+2.4;  y = [H-0.75-2.9, 2.4];  fig = new_figure(W,H);  C = col_layout(W,y,h,0.25);  RC = [194 59 34]/255;
    st = [22.5 0.55 2.5e-3];   % inflow angle, asymmetry fraction, drag cap: central set first
    for a = [22.5 15 30], for b = [0.55 0.4 0.7], for c = [2.5e-3 2e-3 3e-3], if ~isequal([a b c],st(1,:)), st(end+1,:) = [a b c]; end, end, end, end
    VAL = zeros(9,4);
    for j = 1:4
        d = A.S.(G.storm{j});  X = double(B.H.(G.storm{j}).HX);  Q = double(d.CELLS);  if size(Q,2) ~= 9, Q = Q.'; end, if size(X,2) ~= 2, X = X.'; end
        tc = double(d.tc(:));  n = numel(tc);  PF = double(d.PF);  if size(PF,1) ~= n, PF = PF.'; end
        k = Q(:,1);  oc = isfinite(X(:,1));  V = nan(n,27);
        for q = 1:27, V(:,q) = by_step(k(oc),vortex_stress(Q(oc,:),d,k(oc),st(q,:)),n); end
        th = by_step(k,hypot(X(:,1),X(:,2)),n);  ph = by_step(k,X(:,1).*Q(:,6)+X(:,2).*Q(:,7),n);
        T = [by_step(k(oc),hypot(Q(oc,4),Q(oc,5)),n) V th];  o = isfinite(th) & isfinite(PF(:,1));
        P = [PF(:,1:28) ph];  P(~isfinite(P)) = 0;  U = cumtrapz(tc,P,1)/1e3;  x = tc(o)/86400;  E = {T(o,:),U(o,:)};
        for i = 1:2
            ax = cell_axes(fig,C,i,j);  Y = E{i};  lo = min(Y(:,2:28),[],2);  hi = max(Y(:,2:28),[],2);
            fill([x; flipud(x)],[lo; flipud(hi)],RC+0.75*(1-RC),'Parent',ax,'EdgeColor','none');
            if i == 2, plot(ax,[0 x(end)],double(d.Ec(1))*[1 1],'--','Color',0.45*[1 1 1],'LineWidth',1.0); end
            plot(ax,x,Y(:,2),'--','Color',RC,'LineWidth',1.3);  plot(ax,x,Y(:,1),'k-','LineWidth',1.5);  plot(ax,x,Y(:,29),'-.','Color',G.BL,'LineWidth',1.5);
            m = max(Y(:));  set(ax,'XLim',[0 x(end)],'XTick',0:1+(x(end) >= 7):x(end),'YLim',[min(-0.04*m,1.05*min(Y(:))) 1.08*m]);
            if i == 1, head(ax,G.name{j},0.12); else, xlabel(ax,'Day of track'); end
            letter(ax,char('a'+j-1+4*(i-1)),-1.2*(j == 1)-0.7*(j > 1),0.10);
        end
        VAL(:,j) = [nmean(T(o,1)) nmean(T(o,2)) nmean(T(o,29)) U(end,1) U(end,2) U(end,29) min(U(end,2:28)) max(U(end,2:28)) double(d.Ec(1))];
    end
    open_table(G,'FIGURE S12   FigS12_Wind_Stress_Sensitivity.png');  tn = {'mean stress, ERA5 (N m-2)','mean stress, vortex (N m-2)','mean stress, HYCOM (N m-2)','work at the end, ERA5 (kJ m-2)', ...
        'work at the end, vortex (kJ m-2)','work at the end, HYCOM (kJ m-2)','vortex work, lowest of 27 (kJ m-2)','vortex work, highest of 27 (kJ m-2)','peak coherent NIKE (kJ m-2)'};
    for q = 1:9, if q < 4, f = '%.3f'; else, f = '%.1f'; end, table_row(G,tn{q},f,VAL(q,:)); end
    ylabel(C.ax(1,1,fig),'Stress (N m^{-2})','FontSize',7.5);  ylabel(C.ax(2,1,fig),'Wind work (kJ m^{-2})','FontSize',7.5);
    key_strip(fig,0.12,{'line',[0 0 0],'-',1.5,'','ERA5'; 'line',G.BL,'-.',1.5,'','HYCOM surface stress'; 'line',0.45*[1 1 1],'--',1.0,'','Peak coherent NIKE'; ...
        'line',RC,'--',1.3,'','Vortex, central setting'; 'patch',RC+0.75*(1-RC),'',1,'','Vortex, range of 27 settings'},3,G);
    finish(fig,G,'FigS12_Wind_Stress_Sensitivity.png');
end

function m = by_step(k,x,n)
% mean over the ocean cells of each track step
    o = isfinite(x);  c = accumarray(k(o),1,[n 1]);  m = accumarray(k(o),x(o),[n 1])./max(c,1);  m(c == 0) = NaN;
end

function s = vortex_stress(Q,d,k,p)
% stress magnitude of a Holland (1980) vortex with the drag of Large and Pond (1981), capped
    g = @(f) double(d.(f)(:));  a = g('lat_tc');  o = g('lon_tc');  v = g('vmax');  R = g('Rm');  c = g('pc');  U = g('Uh');  h = g('hdg');
    a = a(k);  o = o(k);  v = v(k);  R = R(k);  c = c(k);  U = U(k);  h = h(k);
    dy = (Q(:,3)-a)*111e3;  dx = (Q(:,2)-o)*111e3.*cosd(a);  r = max(hypot(dx,dy),1e3);  t = atan2(dy,dx);
    B = min(max(1.15*exp(1)*v.^2./max(101000-c,100),1),2.5);  f = abs(2*7.2921e-5*sind(a));  x = (R./r).^B;
    V = v.*sqrt(x.*exp(1-x));  V = max(sqrt(V.^2+(r.*f/2).^2)-r.*f/2,0);  b = p(1)*pi/180;
    u = -V.*sin(t+b)+p(2)*U.*cos(h);  w = V.*cos(t+b)+p(2)*U.*sin(h);  q = hypot(u,w);
    s = 1.15*min(max((0.49+0.065*q)*1e-3,1e-3),p(3)).*q.^2;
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
    if isempty(h), h = dir(fullfile(G.root,'**',name)); end
    if isempty(h), error('cannot find %s in %s',name,G.root); end
    [~,k] = max([h.datenum]);  f = fullfile(h(k).folder,h(k).name);  fprintf('using %s (%s)\n',f,h(k).date);
end

function D = load_storms(G)
    keep = {'z','MLD_m','ILD_m','WindStress_Nm2','dNIKE_dt_Wm2','NIKE_coherent_Jm2','NIKE_broadband_Jm2','NIKE_coherent_z_save', ...
        'NIKE_broadband_z_save','NIKE_coherent_z_right','NIKE_coherent_z_left','N2_save','S2_save','Asymmetry_Ratio','phase_tau_uI_deg'};
    for j = 1:4
        f = find_file(G,[G.storm{j} '_V21.mat']);  Q = load(f);
        S = struct();
        for k = 1:numel(keep)
            if ~isfield(Q,keep{k}), error('%s has no %s',f,keep{k}); end
            x = double(Q.(keep{k}));  if isvector(x), x = x(:); end
            S.(keep{k}) = x;
        end
        S.t = as_num(Q.time_tc);  nz = numel(S.z);
        for k = {'N2_save','S2_save'}, if size(S.(k{1}),2) ~= nz-1, S.(k{1}) = S.(k{1}).'; end, end
        for k = {'NIKE_coherent_z_save','NIKE_broadband_z_save','NIKE_coherent_z_right','NIKE_coherent_z_left'}
            if size(S.(k{1}),2) ~= nz, S.(k{1}) = S.(k{1}).'; end    % time x depth
        end
        D.(G.storm{j}) = S;
    end
end

function t = as_num(t)
    if ~isnumeric(t), t = datenum(t); end
    t = double(t(:));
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

function y = pick(A,nu)
    A = double(A);  if size(A,1) ~= numel(nu), A = A.'; end
    y = A(:,1);   % surface level
end

function m = nmean(x),   m = mean(x(isfinite(x)));   end
function m = nmedian(x), m = median(x(isfinite(x))); end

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

function white_line(ax,t,y)
    o = isfinite(y);  plot(ax,t(o),y(o),'w-','LineWidth',1.4);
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
            case 'oline'
                plot(ax,a+[0 0.75],[yy yy],q{3},'Color',q{2},'LineWidth',q{4});
                plot(ax,a+0.375,yy,q{5},'MarkerSize',4.5,'MarkerFaceColor','w','MarkerEdgeColor',q{2});
            case 'omark'
                plot(ax,a+0.375,yy,q{5},'MarkerSize',q{4},'MarkerFaceColor','none','MarkerEdgeColor',q{2},'LineWidth',1.6);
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
