
clear all
clc

N=1; 
LASTN=maxNumCompThreads(N);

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

dbeta=1;
iq=0.01;
dx=0.10;
drU=log(1+dx);
drL=log(1-dx);

mur=zeros(size(mq));
mdr=zeros(size(mq));
for i=1:size(mq,1)
    for j=1:size(mq,2)
        df = @(dr) tpdf((dr-dmu)./ds,dnu)./ds;
        mur(i,j)=integral(@(dr)(dr-drU).^dbeta .* df(dr),drU,Inf);
        mdr(i,j)=-integral(@(dr) (drL-dr).^dbeta .* df(dr),-Inf,drL);
    end
end

mdr=abs(mdr);
dmin=min([mdr(:);mdr(:)]);
dmax=max([mur(:);mdr(:)]);
mURn=(mur-dmin)/(dmax-dmin);
mDRn=(mdr-dmin)/(dmax-dmin);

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

vdum=any(ym >= mev(:,1)' & ym <= mev(:,2)', 2);
vdum=double(vdum);
mls=zeros(size(mlsc,2),3);
mdm=zeros(size(mlsc,2),3);
for i=1:size(mlsc,2)-1
    mls(i,1)=sum(mlsc(:,i))-sum(mlsc(:,end));
    mls(i,2)=sum(mlsc(vdum==0,i))-sum(mlsc(vdum==0,end));
    mls(i,3)=sum(mlsc(vdum==1,i))-sum(mlsc(vdum==1,end));
    mdm(i,1)=funcDM(-1*[mlsc(:,i),mlsc(:,end)],1);
    mdm(i,2)=funcDM(-1*[mlsc(vdum==0,i),mlsc(vdum==0,end)],1);
    mdm(i,3)=funcDM(-1*[mlsc(vdum==1,i),mlsc(vdum==1,end)],1);
end
[mls(:,1),mdm(:,1),mls(:,2),mdm(:,2),mls(:,3),mdm(:,3)]
 
