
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
%moil(:,1:end-1)=log(moil(:,1:1:end-1)./repmat(mv(:,5),1,size(moil(:,1:1:end-1),2)));
mgpr(:,1:3)=log(mgpr(:,1:3));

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

mc0=mc0(:,~(mc0(5,:)==1 & mc0(6,:)==1)); 
 
mg=zeros(size(mgpr,1),2);
msigg=zeros(size(mgpr,1),size(mc0,2));
mempg=zeros(size(mgpr,1),size(mc0,2));
mvarg=zeros(size(mgpr,1),size(mc0,2));
mescg=zeros(size(mgpr,1),size(mc0,2));
moulg=zeros(size(mgpr,1),size(mc0,2));
mshkg=zeros(size(mgpr,1),size(mc0,2));
mlocg=zeros(size(mgpr,1),size(mc0,2));
mshpg=zeros(size(mgpr,1),size(mc0,2));
mcdfg=zeros(size(mgpr,1),size(mc0,2));
mkpcg=zeros(size(mgpr,1),size(mc0,2));
vempg=zeros(size(mgpr,1),1);

for i=iwin+1:size(mgpr,1)
        mc=mgpr(1:i,:);
        vy=diff(mc(:,1));
        vempg(i,1)=mean(mc(1:end-1,1)<=mc(end,1));
        mg(i,:)=[vy(end,1),mc(end,end)];
        for j=vpccg
            vys=vy(1:end-1,1);
            if vy(end,1)>0
                mout=funcPareto(abs(vys(vys>0)),abs(vy(end,1)),j,da0,db0);
                %mout=funcExp(abs(vys(vys>0)),abs(vy(end,1)),j,da0,db0);
                vcols=(mc0(1,:)==j);
                msigg(i,vcols)=((vy(end,1))<0)*-1+((vy(end,1))>0)*1; 
                mempg(i,vcols)=mout.demp;
                mvarg(i,vcols)=mout.dvar;
                mescg(i,vcols)=mout.desc; 
                moulg(i,vcols)=mout.doul;
                mshkg(i,vcols)=mout.dshk;
                mlocg(i,vcols)=mout.dloc;
                mshpg(i,vcols)=mout.dshp;
                mcdfg(i,vcols)=mout.dcdf;
                mkpcg(i,vcols)=mout.idum;
            end
        end
end

my=zeros(size(mgpr,1),5);
msig=zeros(size(moil,1),size(mc0,2));
memp=zeros(size(moil,1),size(mc0,2));
mvar=zeros(size(moil,1),size(mc0,2));
mesc=zeros(size(moil,1),size(mc0,2));
moul=zeros(size(moil,1),size(mc0,2));
mshk=zeros(size(moil,1),size(mc0,2));
mloc=zeros(size(moil,1),size(mc0,2));
mshp=zeros(size(moil,1),size(mc0,2));
mspp=zeros(size(moil,1),size(mc0,2));
mspn=zeros(size(moil,1),size(mc0,2));
mcdf=zeros(size(moil,1),size(mc0,2));
mkpc=zeros(size(moil,1),size(mc0,2));

for i=iwin+1:size(moil,1)
        mc=moil(1:i,:);
        vy=diff(mc(:,1));
        vx=diff(mc(:,3));
        my(i,:)=[vy(end,1),vx(end,1),mc(end,1),mc(end-1,1),mc(end,end)];
        for j=vpcco
            vys=vy(1:end-1,1);
            dy=vy(end,1);
            if dy<=0
                mout=funcPareto(abs(vys(vys<=0)),abs(dy),j,da0,db0);
                %mout=funcExp(abs(vys(vys<=0)),abs(dy),j,da0,db0);
                mspn(i,vcols)=mout.dshp;
            elseif dy>0
                mout=funcPareto(abs(vys(vys>0)),abs(dy),j,da0,db0);
                %mout=funcExp(abs(vys(vys>0)),abs(dy),j,da0,db0);
                mspp(i,vcols)=mout.dshp;
            end
                vcols=(mc0(2,:)==j);
                msig(i,vcols)=((vy(end,1))<0)*-1+((vy(end,1))>0)*1; 
                mvar(i,vcols)=mout.dvar;
                mesc(i,vcols)=mout.desc; 
                moul(i,vcols)=mout.doul;
                mshk(i,vcols)=mout.dshk;
                mloc(i,vcols)=mout.dloc;
                mshp(i,vcols)=mout.dshp;
                mcdf(i,vcols)=mout.dcdf;
                mkpc(i,vcols)=mout.idum;
        end
end

ist=197301;
dst=find(mg(:,end)==ist);
mg=mg(dst:end,:);
msigg=msigg(dst:end,:);
mvarg=mvarg(dst:end,:);
mescg=mescg(dst:end,:);
moulg=moulg(dst:end,:);
mshkg=mshkg(dst:end,:);
mlocg=mlocg(dst:end,:);
mshpg=mshpg(dst:end,:);
mcdfg=mcdfg(dst:end,:);
mkpcg=mkpcg(dst:end,:);
vempg=vempg(dst:end,:);

dst=find(my(:,end)==ist);
my=my(dst:end,:);
msig=msig(dst:end,:);
mvar=mvar(dst:end,:);
mesc=mesc(dst:end,:);
moul=moul(dst:end,:);
mshk=mshk(dst:end,:);
mloc=mloc(dst:end,:);
mshp=mshp(dst:end,:);
mcdf=mcdf(dst:end,:);
mkpc=mkpc(dst:end,:);
 
vy=my(:,1);
vdx=my(:,end)>=198705;           
vy(vdx)=my(vdx,2);   

moutlo=funcDMA(vy,mc0,mkpc,mkpcg,mshk,mshkg,1);
moutuc=funcUC(vy,0.96:0.01:1);

vvec={vpcco,...                           % pareto 1  
      vpccg,...                           % pareto 2 
      [1e-5,1e-4,1e-3,1e-2,1e-1,1e+1],... % c oil  3
      [1e-5,1e-4,1e-3,1e-2,1e-1,1e+1],... % c gpr  4
      [0],...                             % level  5 
      [0,1]};                             % outlr  6;                               
                                                                                                      
vcom=cell(1,numel(vvec));
[vcom{:}]=ndgrid(vvec{:});
mc0=cellfun(@(x) x(:), vcom, 'UniformOutput', false);
mc0=[mc0{:}]';
mc0=mc0(:,~(mc0(5,:)==1 & mc0(6,:)==1)); 
mouto=funcDMA(vy,mc0,mkpc,mkpcg,mshk,mshkg,1);

vvec={vpcco,...                           % pareto 1  
      vpccg,...                           % pareto 2 
      [1e-5,1e-4,1e-3,1e-2,1e-1,1e+1],... % c oil  3
      [1e-5,1e-4,1e-3,1e-2,1e-1,1e+1],... % c gpr  4
      [0,1],...                           % level  5 
      [0]};                               % outlr  6;                               
                                                                                                      
vcom=cell(1,numel(vvec));
[vcom{:}]=ndgrid(vvec{:});
mc0=cellfun(@(x) x(:), vcom, 'UniformOutput', false);
mc0=[mc0{:}]';
mc0=mc0(:,~(mc0(5,:)==1 & mc0(6,:)==1)); 
moutl=funcDMA(vy,mc0,mkpc,mkpcg,mshk,mshkg,1);

vvec={0.01,...                           
      0.01,...                           
      0,...
      0,... 
      0,...                            
      0};                                 
                                                                                                      
vcom=cell(1,numel(vvec));
[vcom{:}]=ndgrid(vvec{:});
mc0=cellfun(@(x) x(:), vcom, 'UniformOutput', false);
mc0=[mc0{:}]';
mc0=mc0(:,~(mc0(5,:)==1 & mc0(6,:)==1)); 
moutx=funcDMA(vy,mc0,mkpc,mkpcg,mshk,mshkg,0);
 
eval(['save brent_nominal_end_of_month_',int2str(1),'.mat'])  
