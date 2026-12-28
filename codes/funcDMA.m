
function mout=funcDMA(vy,mc0,mkpc,mkpcg,mshk,mshkg,idx)


    id=size(mc0,2);
    ik=2;
    
    mG=eye(ik);
    mG(1,1)=idx;

    aPj=zeros(ik,ik,id);
    aWj=zeros(ik,ik,id);
    mlamj=zeros(9,id);
    mdumj=zeros(15,id);
    mthetaj=zeros(ik,id);
    mcompcj=zeros(3,id);
    vpdfj=zeros(id,1); 
    vpofj=zeros(id,1); 
    vnj=ones(id,1)*2;
    vpj=ones(id,1)*0;
    vqj=ones(id,1)*0;
    vVj=ones(id,1)*1e-4;
    vSj=ones(id,1)*0;

    mpm=zeros(size(vy,1),id);
    mdum=zeros(size(vy,1),size(mdumj,1));
    mlam=zeros(size(vy,1),size(mlamj,1));
    mtheta=zeros(size(vy,1),ik);
    mcompc=zeros(size(vy,1),3);
    mP=zeros(size(vy,1),ik);
    mW=zeros(size(vy,1),ik);
    vpdf=zeros(size(vy,1),1);
    vpof=zeros(size(vy,1),1);
    vq=zeros(size(vy,1),1);
    vc=zeros(size(vy,1),1);
    vn=zeros(size(vy,1),1);
    vT=zeros(size(vy,1),1);
    vV=zeros(size(vy,1),1);
    
    vpm=ones(id,1)/id;
    for i=1:size(vy,1)
        for j=1:id
            if i==1
                vF=[1,0];
                mPp=eye(ik)*100;%
                vkap=[1,1];
                vthetap=zeros(ik,1);
                dnp=2;
                dVp=1e-2;
                mWx=zeros(ik,ik);
            else
                vF=[1,mkpc(i-1,j).*mc0(6,j)];
                mPp=aPj(:,:,j);
                mlamj(1,j)=mc0(1,j);  
                mlamj(2,j)=mc0(2,j); 
                %iya=(mc0(5,j)==1 | mc0(6,j)==1);
                %ixa=mkpc(i-1,j) & ~mkpcg(i-1,j); 
                %ixb=~mkpc(i-1,j) & mkpcg(i-1,j); 
                %ixc=mkpc(i-1,j) & mkpcg(i-1,j); 
                %mlamj(3,j)=mc0(3,j).*mc0(5,j).*mshk(i-1,j).*ixa+mc0(3,j).*mc0(6,j).*mshk(i-1,j).*ixa+mc0(3,j).*iya.* mshk(i-1,j).*ixc;
                %mlamj(4,j)=mc0(4,j).*mc0(5,j).*mshkg(i-1,j).*ixb+mc0(4,j).*mc0(6,j).*mshkg(i-1,j).*ixb+mc0(4,j).*iya.* mshkg(i-1,j).*ixc; 
                ixa=mkpc(i-1,j) & ~mkpcg(i-1,j); 
                ixb=~mkpc(i-1,j) & mkpcg(i-1,j); 
                ixc=mkpc(i-1,j) & mkpcg(i-1,j); 
                mlamj(3,j)=mc0(3,j).*(mc0(5,j)+mc0(6,j)).*mshk(i-1,j).*(ixa|ixc);
                mlamj(4,j)=mc0(4,j).*mc0(5,j).*mshkg(i-1,j).*(ixb|ixc);
                vthetap=mthetaj(:,j);
                dnp=vnj(j,1);
                dVp=vVj(j,1);
                vkap(1,1)=max(1e-4,1/(1+mlamj(3,j)));
                vkap(1,2)=max(1e-4,1/(1+mlamj(4,j)));
                %mWx=((1./vkap(1,1))*(1./vkap(1,2))-1)*(mG*mPp*mG');
                mWx=((1./vkap(1,1))+(1./vkap(1,2))-2)*(mG*mPp*mG');

                mlamj(5,j)=vkap(1,1);     
                mlamj(6,j)=vkap(1,2);
                mlamj(7,j)=mkpc(i,j);
                mlamj(8,j)=mkpcg(i,j);
                mlamj(9,j)=mkpcg(i,j).*mkpc(i,j);
            end

                mdumj(1,j)=mc0(5,j).*mkpc(i,j);
                mdumj(2,j)=mc0(5,j).*mkpcg(i,j);
                mdumj(3,j)=mc0(6,j).*mkpc(i,j);
                mdumj(4,j)=double(mc0(5,j) & (mkpc(i,j) | mkpcg(i,j)));
                mdumj(5,j)=mc0(3,j);
                mdumj(6,j)=mc0(4,j);
                mdumj(7,j)=mc0(5,j).*mkpc(i,j) | mc0(5,j).*mkpcg(i,j);
                mdumj(8,j)=(mc0(5,j).*mkpc(i,j)) & ~(mc0(5,j).*mkpcg(i,j));
                mdumj(9,j)=~(mc0(5,j).*mkpc(i,j)) & (mc0(5,j).*mkpcg(i,j));
                mdumj(10,j)=(mc0(5,j).*mkpc(i,j)) & (mc0(5,j).*mkpcg(i,j));
                mdumj(11,j)=~(mc0(5,j).*mkpc(i,j)) & ~(mc0(5,j).*mkpcg(i,j));
                mdumj(12,j)=mc0(5,j);
                mdumj(13,j)=mc0(6,j);
                mdumj(14,j)=mkpc(i,j);
                mdumj(15,j)=mkpcg(i,j);
                
                dnx=dnp;
                dVx=dVp;
                vthetax=mG*vthetap;
                mPx=mG*mPp*mG'+mWx;
                mPx=(mPx+mPx')/2;
                df=vF*vthetax;
                de=vy(i,1)-df;
                dq=vF*mPx*vF'+dVx;
                vK=(mPx*vF')/dq;
                mthetaj(:,j)=vthetax+vK*de;
                mcompcj(1,j)=vF*(mG*mPp*mG')*vF'; %Coefficient Estimation Uncertainty
                mcompcj(2,j)=vF*mWx*vF';          %Coefficient Evolution Uncertainty
                mcompcj(3,j)=dVx;                 %Observational Uncertainty
 
                vpofj(j,1)=df;
                vqj(j,1)=dq;
                vpdfj(j,1)=tpdf(de/sqrt(abs(dq)),dnx)/sqrt(abs(dq));
                vnj(j,1)=dnx+1; 
                vVj(j,1)=dVx+dVx*((de^2/dq)-1)/dnx;
                aWj(:,:,j)=mWx;
                aPj(:,:,j)=((vVj(j,1)*(mPx-vK*vK'*dq))/dVx); 
                aPj(:,:,j)=(aPj(:,:,j)+aPj(:,:,j))/2;
                vSj(j,1)=((de)<=0)*-1+((de)>0)*1;
                vpj(j,1)=vpm(j,1)^0.997;
                
        end

                vpm=vpj/sum(vpj);
                mpm(i,:)=vpm';
                vpdf(i,1)=sum(vpm.*vpdfj);
                vpof(i,1)=sum(vpm.*vpofj);
                vc(i,:)=sum(vpm.*(vpofj-vpof(i,1)).^2); %Model Specification Uncertainty
                vn(i,1)=sum(vpm.*vnj);
                vq(i,1)=sum(vpm.*vqj);
                vV(i,1)=sum(vpm.*vVj);
                
                mdum(i,:)=(mdumj*vpm)';
                mlam(i,:)=(mlamj*vpm)';
                mtheta(i,:)=(mthetaj*vpm)';
                mcompc(i,:)=(mcompcj*vpm)';
                vT(i,1)=sum(mcompc(i,:),2)+vc(i,:);
            
                dsum=sum(vpm.*vpdfj);
                if dsum>0
                    vpm=(vpm.*vpdfj)/dsum; 
                else
                    vpm=ones(id,1)/id;
                    disp('no')
                end

                    awP=sum(bsxfun(@times,aPj,reshape(vpm,1,1,id)),3);
                    vdiff=mthetaj-(mthetaj*vpm);
                    mP(i,:)=diag(awP+(vdiff.*vpm')*vdiff');
                    awW=sum(bsxfun(@times,aWj,reshape(vpm,1,1,id)),3);
                    mW(i,:)=diag(awW);
    end

                    mout.mpm=mpm;
                    mout.mtheta=mtheta;
                    mout.mcompc=mcompc;
                    mout.mdum=mdum;
                    mout.mlam=mlam;
                    mout.mdum=mdum;
                    mout.mP=mP;
                    mout.mW=mW;
                    mout.vpdf=vpdf;
                    mout.vpof=vpof;
                    mout.veps=vy-vpof;
                    mout.vc=vc;
                    mout.vn=vn;
                    mout.vq=vq;
                    mout.vT=vT;
                    mout.vV=vV;

end