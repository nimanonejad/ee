
function mout=funcUC(vy,vlac)


    id=size(vlac,2);
    ik=1;
    

    aPj=zeros(ik,ik,id);
    aWj=zeros(ik,ik,id);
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
    mtheta=zeros(size(vy,1),ik);
    mcompc=zeros(size(vy,1),3);
    mP=zeros(size(vy,1),ik);
    mW=zeros(size(vy,1),ik);
    vpdf=zeros(size(vy,1),1);
    vpof=zeros(size(vy,1),1);
    vq=zeros(size(vy,1),1);
    vc=zeros(size(vy,1),1);
    vlam=zeros(size(vy,1),1);
    vn=zeros(size(vy,1),1);
    vT=zeros(size(vy,1),1);
    vV=zeros(size(vy,1),1);
    
    vpm=ones(id,1)/id;
    for i=1:size(vy,1)
        for j=1:id
            if i==1
                vF=1;
                mPp=eye(ik)*100; 
                vthetap=zeros(ik,1);
                dnp=2;
                dVp=1e-2;
                mWx=zeros(ik,ik);
            else
                vF=1;
                mPp=aPj(:,:,j);
                vthetap=mthetaj(:,j);
                dnp=vnj(j,1);
                dVp=vVj(j,1);
                mWx=((1-vlac(1,j))/vlac(1,j))*mPp;
            end

                dnx=dnp;
                dVx=dVp;
                vthetax=vthetap;
                mPx=mPp+mWx;
                mPx=(mPx+mPx')/2;
                df=vF*vthetax;
                de=vy(i,1)-df;
                dq=vF*mPx*vF'+dVx;
                vK=(mPx*vF')/dq;
  
                mthetaj(:,j)=vthetax+vK*de;
                mcompcj(1,j)=vF*mPp*vF';
                mcompcj(2,j)=vF*mWx*vF';
                mcompcj(3,j)=dVx;
 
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
                vc(i,:)=sum(vpm.*(vpofj-vpof(i,1)).^2);
                vn(i,1)=sum(vpm.*vnj);
                vq(i,1)=sum(vpm.*vqj);
                vV(i,1)=sum(vpm.*vVj);
                
                vlam(i,1)=sum(vpm.*vlac');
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

                    vc(i,:)=sum(vpm.*(vpofj-vpof(i,1)).^2);
                    awP=sum(bsxfun(@times,aPj,reshape(vpm,1,1,id)),3);
                    vdiff=mthetaj-(mthetaj*vpm);
                    mP(i,:)=diag(awP+(vdiff.*vpm')*vdiff');
                    awW=sum(bsxfun(@times,aWj,reshape(vpm,1,1,id)),3);
                    mW(i,:)=diag(awW);

    end

                    mout.mpm=mpm;
                    mout.mtheta=mtheta;
                    mout.mcompc=mcompc;
                    mout.mP=mP;
                    mout.mW=mW;
                    mout.vpdf=vpdf;
                    mout.vpof=vpof;
                    mout.veps=vy-vpof;
                    mout.vc=vc;
                    mout.vlam=vlam;
                    mout.vn=vn;
                    mout.vq=vq;
                    mout.vT=vT;
                    mout.vV=vV;
                    
end