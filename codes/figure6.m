clear all
clc

N = 1; 
LASTN = maxNumCompThreads(N);

mv = xlsread('mg.xls', 'Ark3');
idx_start = find(mv(:,end) == 197301, 1);
idx_end   = find(mv(:,end) == 202611, 1);
mv = mv(idx_start:idx_end, :);

mev = [
    197310, 197403; % Yom Kippur War & OPEC Arab Oil Embargo
    197901, 197904; % Iranian Revolution & Deposition of the Shah
    197911, 198002; % Iran Hostage Crisis & Initial U.S.-Iran Oil Embargo
    198009, 198101; % Outbreak of Iran-Iraq War & Hostage Release
    198405, 198412; % Initial Persian Gulf Tanker War Escalation
    198511, 198608; % Kharg/Sirri Terminal Raids & 1986 Oil Price Crash
    198705, 198808; % U.S. Tanker Escorts (Operation Earnest Will) & UN Ceasefire
    199008, 199102; % Iraqi Invasion of Kuwait & Gulf War
    200109, 200111; % September 11 Attacks & Post-9/11 Demand Shock
    200303, 200305; % U.S.-Led Invasion of Iraq (Major Combat Phase)
    200807, 200812; % 2008 Oil Price Peak & Global Financial Crisis Trough
    201102, 201110; % Libyan Civil War & Arab Spring
    201411, 201602; % OPEC Price War & Global Oil Crash
    201909, 201909; % Abqaiq-Khurais Saudi Oil Facility Attack
    202003, 202005; % COVID-19 Lockdowns, Russia-Saudi Price War & Negative WTI
    202202, 202206; % Russian Invasion of Ukraine (Acute Energy Shock)
    202212, 202302; % EU Seaborne Embargo & G7 Price Cap Rollout
    202310, 202402; % Outbreak of Israel-Hamas War & Red Sea Houthi Shipping Crisis
    202404, 202410; % Direct Iran-Israel Missile & Airstrike Escalations
    202506, 202506; % June 2025 Twelve-Day War
    202602, 202604; % 2026 U.S.-Iran War: Major Air Combat & Strait of Hormuz Closure
    202605, 202606; % First U.S. Naval Blockade & Islamabad Ceasefire Negotiations
    202607, 202611  % Ceasefire Collapse, Reinstated Blockade & Tanker Attacks
];

vtid = (1973 : 1/12 : 2026 + 10/12)';
vy   = log(mv(:,2));
vpof = log(mv(:,3));

start_yr = floor(mev(:,1)/100) + (mod(mev(:,1),100) - 1)/12;
end_yr   = floor(mev(:,2)/100) + (mod(mev(:,2),100))/12;


F_2020 = [
    58.50; % 2019-11
    58.50; % 2019-12
    59.50; % 2020-01
    59.50; % 2020-02
    40.00; % 2020-03
    59.45; % 2020-04
    29.50; % 2020-05
    34.50  % 2020-06
];

F_2026 = [
    52.00; % 2025-11
    52.00; % 2025-12
    49.00; % 2026-01
    50.00; % 2026-02
    66.00; % 2026-03
    84.00; % 2026-04
    83.00; % 2026-05
    84.00  % 2026-06
];

REV_2020 = diff(log(F_2020), 1, 1);
REV_2026 = diff(log(F_2026), 1, 1);

months_REV = {'Dec', 'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun'};

blue_col   = [0 0.4470 0.7410];
orange_col = [0.8500 0.3250 0.0980];

figure('Color', 'w', 'Position', [100 100 1150 420]);

subplot(2,2,1)
hold on

yl1 = [0 8];
yticks_vec1 = linspace(0, 8, 6);
grey_color = [0.85 0.85 0.85];

for i = 1:size(mev, 1)
    x_patch = [start_yr(i), end_yr(i), end_yr(i), start_yr(i)];
    y_patch = [yl1(1), yl1(1), yl1(2), yl1(2)];
    patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

h1 = plot(vtid, vy,   'Color', blue_col,   'LineWidth', 1.1);
h2 = plot(vtid, vpof, 'Color', orange_col, 'LineWidth', 1.1);

xlim([min(vtid) max(vtid)])
ylim(yl1)
yticks(yticks_vec1)

ax1 = gca;
ax1.XMinorTick = 'on';
ax1.YMinorTick = 'on';
ax1.TickDir = 'out';
ytickformat('%.2f');
xlabel('Time')
ylabel('Value')

legend([h1, h2], {'Crude oil-related', 'Non-crude oil-related'}, 'Box', 'off', 'Orientation', 'vertical', 'Location', 'northwest', 'FontSize', 11);
title('(a): Monthly log-Artificial Intelligence-GPR indices.', 'FontWeight', 'normal');
hold off

subplot(2,2,2)
hold on

yl2 = [-0.80 0.60];
yticks_vec2 = linspace(-0.80, 0.60, 6);

Y_rev = [REV_2026, REV_2020];
b = bar(1:7, Y_rev, 'grouped');

b(1).FaceColor = blue_col;
b(2).FaceColor = orange_col;
b(1).EdgeColor = 'none';
b(2).EdgeColor = 'none';

yline(0, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.7, 'HandleVisibility', 'off');

xlim([0.4 7.6])
ylim(yl2)
xticks(1:7)
xticklabels(months_REV)
yticks(yticks_vec2)

ax2 = gca;
ax2.XMinorTick = 'on';
ax2.XAxis.MinorTickValues = 1.5:1:6.5;
ax2.YMinorTick = 'on';
ax2.TickDir = 'out';
ytickformat('%.2f');
xlabel('Time')
ylabel('Value')

legend(b, {'U.S.-Iran conflict', 'COVID-19'}, 'Box', 'off', 'Orientation', 'vertical', 'Location', 'Northwest', 'FontSize', 11);
title('(b): WTI monthly log forecast revisions.', 'FontWeight', 'normal');
hold off

eval(['load wti_nominal_end_of_month_pareto_',int2str(1),'.mat'])

mlsc(:,1)=log(moutlo.vpdf);
mlsc(:,2)=log(moutl.vpdf);
mlsc(:,3)=log(mouto.vpdf);
mlsc(:,4)=log(moutuc.vpdf);
mlsc(:,5)=log(moutx.vpdf);

meps(:,1)=moutlo.veps.^2;
meps(:,2)=moutl.veps.^2;
meps(:,3)=mouto.veps.^2;
meps(:,4)=moutuc.veps.^2;
meps(:,5)=moutx.veps.^2;

mpof(:,1)=moutlo.vpof;
mpof(:,2)=moutl.vpof;
mpof(:,3)=mouto.vpof;
mpof(:,4)=moutuc.vpof;
mpof(:,5)=moutx.vpof;

ms(:,1)=moutlo.vV;
ms(:,2)=moutl.vV;
ms(:,3)=mouto.vV;
ms(:,4)=moutuc.vV;
ms(:,5)=moutx.vV;

mn(:,1)=moutlo.vn;
mn(:,2)=moutl.vn;
mn(:,3)=mouto.vn;
mn(:,4)=moutuc.vn;
mn(:,5)=moutx.vn;

mq(:,1)=moutlo.vq;
mq(:,2)=moutl.vq;
mq(:,3)=mouto.vq;
mq(:,4)=moutuc.vq;
mq(:,5)=moutx.vq;

vtx=vt(size(vt,1)-size(mlsc,1)+1:end,:);
 
ist=198601;
dst=find(vtx(:,end)==ist);
mlsc=mlsc(dst:end,:);
mpof=mpof(dst:end,:);
msig=msig(dst:end,:);
mn=mn(dst:end,:);
mq=mq(dst:end,:);
vy=vy(dst:end,:);

dbeta=0;
iq=0.01;
dx=0.10;
drU=log(1+dx);
drL=log(1-dx);

mpu=zeros(size(mq));
mpd=zeros(size(mq));
mur=zeros(size(mq));
mdr=zeros(size(mq));
mls=zeros(size(mq));
mvarl=zeros(size(mq));
mvaru=zeros(size(mq));
mesl=zeros(size(mq));
mesu=zeros(size(mq));
for i=1:size(mq,1)
    for j=1:size(mq,2)
        dmu=mpof(i,j);
        ds=sqrt(ms(i,j));
        dq=sqrt(mq(i,j));
        dnu=mn(i,j);
        mpu(i,j)=1-tcdf((drU-dmu)/ds,dnu);
        mpd(i,j)=tcdf((drL-dmu)/ds,dnu);
        df = @(dr) tpdf((dr-dmu)./ds,dnu)./ds;
        mur(i,j)=integral(@(dr)(dr-drU).^dbeta .* df(dr),drU,Inf);
        mdr(i,j)=-integral(@(dr) (drL-dr).^dbeta .* df(dr),-Inf,drL);
        mvarl(i,j)=dmu+ds*norminv(iq);
        mesl(i,j)=dmu-ds*normpdf(norminv(iq))/iq;
        qL=tinv(iq,dnu);
        qU=tinv(1-iq,dnu);
        mvarl(i,j)=dmu+ds*qL;
        mesl(i,j)=dmu-ds*(dnu+qL^2)/(dnu-1)*tpdf(qL,dnu)/iq;
        mvaru(i,j)=dmu+ds*qU;
        mesu(i,j)=dmu+ds*(dnu+qU^2)/(dnu-1)*tpdf(qU,dnu)/iq;
        dxl=-vy(i,1);
        dvarl=-mvarl(i,j);
        desl=-mesl(i,j);
        dxu=vy(i,1);
        dvaru=mvaru(i,j);
        desu=mesu(i,j);
        dlossl=exp(-desl)*(dvarl-desl+(dxl-dvarl)*(dxl>dvarl)/iq-1);
        dlossu=exp(-desu)*(dvaru-desu+(dxu-dvaru)*(dxu>dvaru)/iq-1);
        mls(i,j)=dlossl+dlossu;
        amd(:,i,j)=dmu+ds*trnd(dnu,1,1e+3);
    end
end

% mlg=zeros(size(mlsc));
% dz=(vy-dmuc)./ dsc;
% dW=1;     
% dW=normpdf(dz,0,1);
% dW=(1-normpdf(dz,0,1)/normpdf(0,0,1));
% dW=normcdf(dz,0,1);
% dW=1-normcdf(dz,0,1);

% for i=1:size(mq,2)
% mz=(squeeze(amd(:,:,i))'-dmuc)./dsc;   
% mlg(:,i)=dW.*mlsc(:,i)+(1-dW).*log(max(mean(normcdf(mz,0,1),2),realmin));
% end

% vdm=zeros(size(mlg,2),1);
% for i=1:size(mlg,2)-1
%     vdm(i,1)=funcDM(-1*[mlg(:,i),mlg(:,end)],1);
% end
% sum(mlg)-sum(mlg(:,end))
% vdm
 
mdr=abs(mdr);
dmin=min([mdr(:);mdr(:)]);
dmax=max([mur(:);mdr(:)]);
mURn=(mur-dmin)/(dmax-dmin);
mDRn=(mdr-dmin)/(dmax-dmin);
mNRn=mURn-mDRn;

vtx=vtx(size(vtx,1)-size(mlsc,1)+1:end,1);
for i=1:size(mlsc,1)
    mdm(i,1)=sum(mlsc(max(i-36,1):i,1)-mlsc(max(i-36,1):i,end));
    mdm(i,2)=funcDM(-1*[mlsc(max(i-36,1):i,1),mlsc(max(i-36,1):i,end)],1);  
    mdm(i,3)=mlsc(i,1)-mlsc(i,end);
    mdm(i,4)=vtx(i,1);
end

vpcco=[0.010,0.025,0.050,0.100,0.150,0.200];
vpccg=[0.010,0.025,0.050,0.100,0.150,0.200];
vvec={vpcco,...                           % pareto 1  
      vpccg,...                           % pareto 2 
      [1e-5,1e-4,1e-3,1e-2,1e-1,1e+1],... % c oil  3
      [1e-5,1e-4,1e-3,1e-2,1e-1,1e+1],... % c gpr  4
      [0,1],...                           % level  5 
      [0,1]};                             % outlr  6;                               
                                                                                                      
vcom=cell(1,numel(vvec));
[vcom{:}]=ndgrid(vvec{:});
mc0=cellfun(@(x) x(:), vcom, 'UniformOutput', false);
mc0=[mc0{:}]';

% mc0=mc0(:,~(mc0(5,:)==1 & mc0(6,:)==1)); 
% mpm=moutlo.mpm;

% idx_level = (mc0(5,:) ==0 & mc0(6,:) ==0 );
% prob_level = sum(mpm(:, idx_level), 2);
% plot([moutlo.mcompc(:,1)./moutlo.vT,moutlo.mcompc(:,2)./moutlo.vT,moutlo.vc./moutlo.vT])

dates=datetime(1986,1,1):calmonths(1):datetime(2026,11,1);
ym=year(dates)'*100+month(dates)';

mev = [
    197310, 197403; % Yom Kippur War & OPEC Arab Oil Embargo
    197901, 197904; % Iranian Revolution & Deposition of the Shah
    197911, 198002; % Iran Hostage Crisis & Initial U.S.-Iran Oil Embargo
    198009, 198101; % Outbreak of Iran-Iraq War & Hostage Release
    198405, 198412; % Initial Persian Gulf Tanker War Escalation
    198511, 198608; % Kharg/Sirri Terminal Raids & 1986 Oil Price Crash
    198705, 198808; % U.S. Tanker Escorts (Operation Earnest Will) & UN Ceasefire
    199008, 199102; % Iraqi Invasion of Kuwait & Gulf War
    200109, 200111; % September 11 Attacks & Post-9/11 Demand Shock
    200303, 200305; % U.S.-Led Invasion of Iraq (Major Combat Phase)
    200807, 200812; % 2008 Oil Price Peak & Global Financial Crisis Trough
    201102, 201110; % Libyan Civil War & Arab Spring
    201411, 201602; % OPEC Price War & Global Oil Crash
    201909, 201909; % Abqaiq-Khurais Saudi Oil Facility Attack
    202003, 202005; % COVID-19 Lockdowns, Russia-Saudi Price War & Negative WTI
    202202, 202206; % Russian Invasion of Ukraine (Acute Energy Shock)
    202212, 202302; % EU Seaborne Embargo & G7 Price Cap Rollout
    202310, 202402; % Outbreak of Israel-Hamas War & Red Sea Houthi Shipping Crisis
    202404, 202410; % Direct Iran-Israel Missile & Airstrike Escalations
    202506, 202506; % June 2025 Twelve-Day War
    202602, 202604; % 2026 U.S.-Iran War: Major Air Combat & Strait of Hormuz Closure
    202604, 202606; % First U.S. Naval Blockade & Islamabad Ceasefire Negotiations
    202607, 202612  % Ceasefire Collapse, Reinstated Blockade & Tanker Attacks
];

% vdum=any(ym >= mev(:,1)' & ym <= mev(:,2)', 2);
% vdum=double(vdum);
% mls=zeros(size(mlsc,2),3);
% mdm=zeros(size(mlsc,2),3);
% for i=1:size(mlsc,2)-1
%     mls(i,1)=sum(mlsc(:,i))-sum(mlsc(:,end));
%     mls(i,2)=sum(mlsc(vdum==0,i))-sum(mlsc(vdum==0,end));
%     mls(i,3)=sum(mlsc(vdum==1,i))-sum(mlsc(vdum==1,end));
%     mdm(i,1)=funcDM(-1*[mlsc(:,i),mlsc(:,end)],1);
%     mdm(i,2)=funcDM(-1*[mlsc(vdum==0,i),mlsc(vdum==0,end)],1);
%     mdm(i,3)=funcDM(-1*[mlsc(vdum==1,i),mlsc(vdum==1,end)],1);
% end
% [mls(:,1),mdm(:,1),mls(:,2),mdm(:,2),mls(:,3),mdm(:,3)]


subplot(2,2,3)
hold on

% Numeric decimal year vector: monthly from 1986m1 to 2026m11
N = size(mURn, 1);
t_yr = 1986 + (0:N-1)' / 12;

blue_col   = [0 0.4470 0.7410];
orange_col = [0.8500 0.3250 0.0980];
grey_color = [0.85 0.85 0.85];

% Compute y-limits with 6 evenly spaced ticks
y_min = floor(min(mURn(:,[1,end]), [], 'all') * 10) / 10;
y_max = ceil(max(mURn(:,[1,end]), [], 'all') * 10) / 10;
yl = [y_min y_max];
yticks_vec = linspace(yl(1), yl(2), 6);

% Shaded areas where vy > 0.1
turmoil = vy(:) > 0.1;
d = diff([0; turmoil; 0]);
start_idx = find(d == 1);
end_idx   = find(d == -1) - 1;

half_month = 1 / 24;
for i = 1:length(start_idx)
    x_patch = [t_yr(start_idx(i)) - half_month, t_yr(end_idx(i)) + half_month, ...
               t_yr(end_idx(i)) + half_month, t_yr(start_idx(i)) - half_month];
    y_patch = [yl(1), yl(1), yl(2), yl(2)];
    patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

% Plot Proposed model and Benchmark
h1 = plot(t_yr, mURn(:,1),   '-', 'Color', blue_col,   'LineWidth', 1.1);
h2 = plot(t_yr, mURn(:,end), '-', 'Color', orange_col, 'LineWidth', 1.1);

% Axis limits, ticks, and labels
xlim([t_yr(1) t_yr(end)])
ylim(yl)
yticks(yticks_vec)

ax3 = gca;
ax3.XAxis.TickValues = 1986:5:2026;
ax3.XAxis.MinorTickValues = 1986:1:2026;
ax3.XMinorTick = 'on';
ax3.YMinorTick = 'on';
ax3.TickDir = 'out';
ytickformat('%.2f');

xlabel('Year')
ylabel('Value')

legend([h1, h2], {'Proposed model', 'Benchmark'}, ...
    'Box', 'off', 'Orientation', 'vertical', 'Location', 'northwest', 'FontSize', 11);
title('(c): One-month-ahead probability of a 10% return increase.', 'FontWeight', 'normal');
hold off

subplot(2,2,4)
hold on

% Numeric decimal year vector: monthly from 1986m1 to 2026m11
N = size(mDRn, 1);
t_yr = 1986 + (0:N-1)' / 12;

blue_col   = [0 0.4470 0.7410];
orange_col = [0.8500 0.3250 0.0980];
grey_color = [0.85 0.85 0.85];

% Compute y-limits with 6 evenly spaced ticks
y_min = floor(min(mDRn(:,[1,end]), [], 'all') * 10) / 10;
y_max = ceil(max(mDRn(:,[1,end]), [], 'all') * 10) / 10;
yl = [y_min y_max];
yticks_vec = linspace(yl(1), yl(2), 6);

% Shaded areas where vy > 0.1
turmoil = vy(:) <- 0.1;
d = diff([0; turmoil; 0]);
start_idx = find(d == 1);
end_idx   = find(d == -1) - 1;

half_month = 1 / 24;
for i = 1:length(start_idx)
    x_patch = [t_yr(start_idx(i)) - half_month, t_yr(end_idx(i)) + half_month, ...
               t_yr(end_idx(i)) + half_month, t_yr(start_idx(i)) - half_month];
    y_patch = [yl(1), yl(1), yl(2), yl(2)];
    patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

% Plot Proposed model and Benchmark
h1 = plot(t_yr, mDRn(:,1),   '-', 'Color', blue_col,   'LineWidth', 1.1);
h2 = plot(t_yr, mDRn(:,end), '-', 'Color', orange_col, 'LineWidth', 1.1);

% Axis limits, ticks, and labels
xlim([t_yr(1) t_yr(end)])
ylim(yl)
yticks(yticks_vec)

ax3 = gca;
ax3.XAxis.TickValues = 1986:5:2026;
ax3.XAxis.MinorTickValues = 1986:1:2026;
ax3.XMinorTick = 'on';
ax3.YMinorTick = 'on';
ax3.TickDir = 'out';
ytickformat('%.2f');

xlabel('Year')
ylabel('Value')

legend([h1, h2], {'Proposed model', 'Benchmark'}, ...
    'Box', 'off', 'Orientation', 'vertical', 'Location', 'northwest', 'FontSize', 11);
title('(d): One-month-ahead probability of a 10% return decrease.', 'FontWeight', 'normal');
hold off

