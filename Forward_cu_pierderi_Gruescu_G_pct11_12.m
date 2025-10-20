% Punctele 11 & 12 - domeniul factorului de umplere pentru componente reale
% Calculul simbolic (literal)

syms Vg D R n Ron VD1 VD2 VD4 Rc ILM VC VLMon VLMoff ICon ICoff M Vo Po
% Rc=0;
Vg=Vo/M;
VLMon=1/n*(-VD1-Ron*ILM/n+Vg-1/n*ILM*R*Rc/(R+Rc)-VC*R/(R+Rc)); 
ICon=ILM/n*R/(R+Rc)-VC/(R+Rc);
VLMoff=1/(n+1)*(-VD4-1/(n+1)*ILM*R*Rc/(R+Rc)-VC*R/(R+Rc)-VD4); 
ICoff=ILM/(n+1)*R/(R+Rc)-VC/(R+Rc);

solution=solve(D*VLMon+(1-D)*VLMoff, D*ICon+(1-D)*ICoff, VC,ILM);
VC=simplify(solution.VC); % pretty(VC),
ILM=simplify(solution.ILM); % pretty(ILM);

Voon=simplify(1/n*ILM*R*Rc/(R+Rc)+VC*R/(R+Rc));
Vooff=simplify(1/(n+1)*ILM*R*Rc/(R+Rc)+VC*R/(R+Rc));
Vorms=sqrt(D*Voon^2+(1-D)*Vooff^2);

Duty=solve(D*Voon+(1-D)*Vooff-Vo, D);

% Date de proiectare din enuntul temei
Vgmin=24; Vgmax=28; Vo=5; Pomax=20; Pomin=10; fs=80e3; Ron=0.55; VD1=0.9; VD2=0.9; VD4=0.9; Rc=1.7;
% n=0.54;
n=1.1429;

Mmin=Vo/Vgmax; Mmax=Vo/Vgmin; dM=(Mmax-Mmin)/10;
Rmin=0.8*Vo^2./Pomax; Rmax=1.2*Vo^2./Pomin; dR=(Rmax-Rmin)/10;

Mcalcul=Mmin:dM:Mmax;  Rcalcul=Rmin:dR:Rmax;
for i=1:length(Mcalcul)
    for j=1:length(Rcalcul)
        M=Mcalcul(i); R=Rcalcul(j); 
        Dcalcul(i,j)=max(eval(Duty));
        D=Dcalcul(i,j);
        VCcalcul=eval(VC);
        ILMcalcul=eval(ILM);
        Vooncalcul=eval(Voon); Vooffcalcul=eval(Vooff); Pocalcul(j)=(D*Vooncalcul^2+(1-D)*Vooffcalcul^2)/R; Po=Pocalcul(j);
        IQrms=sqrt(D)*1/n*ILMcalcul;
        ID1med=D*1/n*ILMcalcul;
        ID2med=(1-D)*1/(n+1)*ILMcalcul;
        ID4med=(1-D)*1/(n+1)*ILMcalcul;
        PQ=IQrms^2*Ron;
        PD1=VD1*ID1med; PD2=VD2*ID2med; PD4=VD4*ID4med;
        ICon=ILMcalcul/n*R/(R+Rc)-VCcalcul/(R+Rc); ICoff=ILMcalcul/(n+1)*R/(R+Rc)-VCcalcul/(R+Rc);
        PC=Rc*(D*ICon^2+(1-D)*ICoff^2);
        eta(i,j)=Po/(Po+PQ+PD1+PD2+PD4+PC)*100;
    end
end
mesh(Pocalcul,Vo./Mcalcul,Dcalcul);
figure; mesh(Pocalcul,Vo./Mcalcul,eta);
Dmin=min(min(Dcalcul)), Dmax=max(max(Dcalcul)), etamin=min(min(eta)), etamax=max(max(eta)),

% Verificare intr-un punct de functionare dat de perechea (M,R)
        M=Mmax; R=Rmax; 
        D=max(eval(Duty));
        VCcalcul=eval(VC);
        ILMcalcul=eval(ILM);
        Vooncalcul=eval(Voon); Vooffcalcul=eval(Vooff); Po=(D*Vooncalcul^2+(1-D)*Vooffcalcul^2)/R; 
        IQrms=sqrt(D)*1/n*ILMcalcul;
        ID1med=D*1/n*ILMcalcul;
        ID2med=(1-D)*1/(n+1)*ILMcalcul;
        ID4med=(1-D)*1/(n+1)*ILMcalcul;
        PQ=IQrms^2*Ron;
        PD1=VD1*ID1med; PD2=VD2*ID2med; PD4=VD4*ID4med;
        ICon=ILMcalcul/n*R/(R+Rc)-VCcalcul/(R+Rc); ICoff=ILMcalcul/(n+1)*R/(R+Rc)-VCcalcul/(R+Rc);
        PC=Rc*(D*ICon^2+(1-D)*ICoff^2);
        eta1=Po/(Po+PQ+PD1+PD2+PD4+PC)*100,
        
        IQmed=D*1/n*ILMcalcul;  % se va actualiza functie de topologie
        eta2=Po/(Vo/M*IQmed)*100,
