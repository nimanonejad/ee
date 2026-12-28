
clear all
clc

N=1; 
LASTN=maxNumCompThreads(N);

mtstream=RandStream('mt19937ar');
RandStream.setGlobalStream(mtstream);
 
ib=185909;
ie=202611;
da0=4.00;
db0=2.00;
iwin=10*12;
iwib=10*12;
 
mv=xlsread('mg.xls','Ark2');
vt=mv(find(mv(:,end)==ib):find(mv(:,end)==ie),end);
mv=mv(find(mv(:,end)==ib):find(mv(:,end)==ie),:);
mgpr=mv(find(mv(:,end)==190001):find(mv(:,end)==ie),:);
mgpr=mgpr(:,[6:end]);
moil=mv(:,[1:4,end]);
moil(:,1:end-1)=log(moil(:,1:1:end-1));
mgpr(:,1:3)=log(mgpr(:,1:3));

va=diff(moil(:,1));
[kurtosis(va(va>0)),kurtosis(va(va<0))]
va=diff(moil(:,2));
[kurtosis(va(va>0)),kurtosis(va(va<0))]
va=diff(mgpr(:,1));
[kurtosis(va(va>0))]

imxc=51;
vals=diff(moil(:,2));
vls=abs(vals(vals>0,1));
vls=sort(vls,1,'descend'); 
vls=vls(1:imxc+1,1);  
dloc=vls(end,1);
ds=sum(log(vls(1:end-1,1)/dloc));
dshp=(da0+(size(vls,1)-1))/(db0+ds); 
vls=sort(vls,1,'ascend'); 
mcdf(:,1)=(1:size(vls,1))' / size(vls,1);
mcdf(:,2)=1-(dloc./vls).^dshp;
[~,dpvl]=kstest(vls,'CDF',[vls,mcdf(:,2)]);
dprl=gamcdf(3,da0,1/db0);
dprm=1-dprl;
dpr=dprl/dprm;
dpsl=gamcdf(3,da0+size(vls,1)-1,1/(db0+ds));
dpsm=1-dpsl; 
dps=dpsl/dpsm;
dlbf=log(dps/dpr);
[dshp,dlbf,dpvl]

vls=abs(vals(vals<0,1));
vls=sort(vls,1,'descend'); 
vls=vls(1:imxc+1,1);  
dloc=vls(end,1);
ds=sum(log(vls(1:end-1,1)/dloc));
dshp=(da0+(size(vls,1)-1))/(db0+ds); 
vls=sort(vls,1,'ascend'); 
mcdf(:,1)=(1:size(vls,1))' / size(vls,1);
mcdf(:,2)=1-(dloc./vls).^dshp;
[~,dpvl]=kstest(vls,'CDF',[vls,mcdf(:,2)]);
dprl=gamcdf(3,da0,1/db0);
dprm=1-dprl;
dpr=dprl/dprm;
dpsl=gamcdf(3,da0+size(vls,1)-1,1/(db0+ds));
dpsm=1-dpsl; 
dps=dpsl/dpsm;
dlbf=log(dps/dpr);
[dshp,dlbf,dpvl]

vals=diff(mgpr(:,1));
vls=abs(vals(vals>0,1));
vls=sort(vls,1,'descend'); 
vls=vls(1:imxc+1,1);  
dloc=vls(end,1);
ds=sum(log(vls(1:end-1,1)/dloc));
dshp=(da0+(size(vls,1)-1))/(db0+ds); 
vls=sort(vls,1,'ascend'); 
mcdf(:,1)=(1:size(vls,1))' / size(vls,1);
mcdf(:,2)=1-(dloc./vls).^dshp;
[~,dpvl]=kstest(vls,'CDF',[vls,mcdf(:,2)]);
dprl=gamcdf(3,da0,1/db0);
dprm=1-dprl;
dpr=dprl/dprm;
dpsl=gamcdf(3,da0+size(vls,1)-1,1/(db0+ds));
dpsm=1-dpsl; 
dps=dpsl/dpsm;
dlbf=log(dps/dpr);
[dshp,dlbf,dpvl]


 