
clear all
clc

N=1; 
LASTN=maxNumCompThreads(N);

eval(['load brent_nominal_monthly_pareto_',int2str(1),'.mat']) 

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
    202607, 202611  % Ceasefire Collapse, Reinstated Blockade & Tanker Attacks
];


ist = 197212;
dst = find(moil(:,end) == ist);
moil = moil(dst:end,:);
vy = diff(moil(:,2));
vtid = (1973:1/12:2027)';
vtid = vtid(1:end-2,1);
start_yr = floor(mev(:,1)/100) + (mod(mev(:,1),100)-1)/12;
end_yr = floor(mev(:,2)/100) + (mod(mev(:,2),100))/12; 

vdum = moutlo.mdum(:,1);
vtid_dum = vtid(end - length(vdum) + 1 : end);
subplot(2,2,1)
hold on
h1 = plot(vtid_dum, vdum, 'Color', [0 0.4470 0.7410], 'LineWidth', 1.1);
xlim([min(vtid) max(vtid)])
yl =[0,1];
yticks_vec = linspace(0, 1, 6); % [0, 0.2, 0.4, 0.6, 0.8, 1.0]
ylim(yl)
yticks(yticks_vec) 

grey_color = [0.85 0.85 0.85];
for i = 1:size(mev, 1)
    x_patch = [start_yr(i), end_yr(i), end_yr(i), start_yr(i)];
    y_patch = [yl(1), yl(1), yl(2), yl(2)];
    p = patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none');
    uistack(p, 'bottom');
end
ax = gca;
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
ax.TickDir = 'out';
ytickformat('%.2f');
xlabel('Time')
ylabel('Value') 
title('(a): Posterior probability of a level shift.', 'FontWeight', 'normal');
hold off

vdum = moutlo.mdum(:,3);
vtid_dum = vtid(end - length(vdum) + 1 : end);
subplot(2,2,2)
hold on
h1 = plot(vtid_dum, vdum, 'Color', [0 0.4470 0.7410], 'LineWidth', 1.1);
xlim([min(vtid) max(vtid)])
yl =[0,1];
yticks_vec = linspace(0, 1, 6); % [0, 0.2, 0.4, 0.6, 0.8, 1.0]
ylim(yl)
yticks(yticks_vec) 

grey_color = [0.85 0.85 0.85];
for i = 1:size(mev, 1)
    x_patch = [start_yr(i), end_yr(i), end_yr(i), start_yr(i)];
    y_patch = [yl(1), yl(1), yl(2), yl(2)];
    p = patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none');
    uistack(p, 'bottom');
end
ax = gca;
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
ax.TickDir = 'out';
ytickformat('%.2f');
xlabel('Time')
ylabel('Value') 
title('(b): Posterior probability of an outlier.', 'FontWeight', 'normal');
hold off

subplot(2,2,3)
hold on
h_oil=plot(vtid_dum, moutlo.mdum(:,8), 'Color', [0 0.4470 0.7410], 'LineWidth', 1.1);
h_gdp=plot(vtid_dum, moutlo.mdum(:,9), 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.2);
xlim([min(vtid) max(vtid)])
ylim(yl)
yticks(yticks_vec) 
for i = 1:size(mev, 1)
    x_patch = [start_yr(i), end_yr(i), end_yr(i), start_yr(i)];
    y_patch = [yl(1), yl(1), yl(2), yl(2)];
    p = patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none');
    uistack(p, 'bottom');
end
ax = gca;
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
ax.TickDir = 'out';
ytickformat('%.2f');
xlabel('Time')
ylabel('Value') 
legend([h_oil, h_gdp], {'Crude oil price ', 'GPR'}, ...
'Box', 'off', ...
'Orientation', 'vertical', ...
'Location', 'northwest', ...
'FontSize', 11);
title('(c): Posterior probabilities of crude oil price returns- and GPR-only level shifts.', 'FontWeight', 'normal');

vdum = moutlo.mdum(:,10);
vtid_dum = vtid(end - length(vdum) + 1 : end);
subplot(2,2,4)
hold on
h1 = plot(vtid_dum, vdum, 'Color', [0 0.4470 0.7410], 'LineWidth', 1.1);
xlim([min(vtid) max(vtid)])
yl =[0,1];
yticks_vec = linspace(0, 1, 6); % [0, 0.2, 0.4, 0.6, 0.8, 1.0]
ylim(yl)
yticks(yticks_vec) 
grey_color = [0.85 0.85 0.85];
for i = 1:size(mev, 1)
    x_patch = [start_yr(i), end_yr(i), end_yr(i), start_yr(i)];
    y_patch = [yl(1), yl(1), yl(2), yl(2)];
    p = patch(x_patch, y_patch, grey_color, 'EdgeColor', 'none');
    uistack(p, 'bottom');
end
ax = gca;
ax.XMinorTick = 'on';
ax.YMinorTick = 'on';
ax.TickDir = 'out';
ytickformat('%.2f');
xlabel('Time')
ylabel('Value') 
title('(d): Posterior probability of joint level shift.', 'FontWeight', 'normal');
hold off

 

