 
function [dpval,dstat]=funcDM(mC,ih)

    it=size(mC,1);
    vL=mC(:,1)-mC(:,2);
    dLbar=mean(vL);
    iLag=max(ih-1,0);
    dLRV=funcNW(vL,iLag);
    dDM=sqrt(it)*dLbar/sqrt(dLRV);
    dhln= (it+1-2*ih + ih*(ih-1)/it)/it;
    dstat=dDM*sqrt(dhln);
    %dpval=2*(1-tcdf(abs(dstat),it-1));
    dpval=tcdf(dstat,it -1);
end