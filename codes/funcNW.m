
function domg=funcNW(vz,ilag)

    [inc,ik]=size(vz);
    vz=vz-ones(size(vz,1),1)*mean(vz);
    dvar=vz'*vz/inc; 
    domg=dvar;
    if ilag>0
       for ii=1:ilag
          vzlag=[zeros(ii,ik);vz(1:inc-ii,:)];
          dgam=(vz'*vzlag+vzlag'*vz)/inc;
          dw=1-(ii/(ilag+1));
          domg=domg+dw*dgam;
       end
    end
    
end



   
   










