
function mout=funcPareto(vls,dls,dc,da0,db0)

    vlx=vls;
    vls=sort(vls,1,'descend');
    imc=round(dc*size(vls,1));
    vls=vls(1:imc+1,1);  
    dloc=vls(end,1);
    dshp=(da0+(size(vls,1)-1))/(db0+sum(log(vls(1:end-1,1)/dloc)));
    if dshp>=1; dshp=dshp+1; end
    dcdf=0;
    dinv=dloc*dc^(-1/dshp);
    if dls>=dloc; dcdf=(1-(dloc/dls)^dshp); end
    mout.demp=mean(vlx<=dls);
    mout.dvar=dloc*dc^(-1/dshp);
    mout.desc=dshp*dloc/(dshp-1);
    mout.doul=dls-dloc*dc^(-1/dshp);
    mout.dshk=dshp/(dshp-1);
    mout.doul=(dloc*(1/(dc/0.5))^(1/dshp)/std(vlx(vlx<dloc)))^2;
    mout.dshk=(mout.desc/std(vlx(vlx<dloc)))^2;
    mout.dloc=dloc;
    mout.dshp=dshp;
    mout.dcdf=dcdf;
    mout.idum=(dls>dinv)*1; 

end

