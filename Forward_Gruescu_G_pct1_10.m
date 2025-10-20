clear all; close all; clc;

syms Vg D dVc Dmax R L LM C N1 Al l Hmax n n1 n2 n3 IL ILM VC VLon VLMon VLoff VLMoff ICon ICoff M Vo dVo Po fs;


VLon= (n3/n1)*Vg-VC; 
VLoff=-VC;
VLMon=Vg; 
ICon=IL-VC/R;
VLMoff=(n1/n2)*(-Vg); 
ICoff=IL-VC/R;


solution=solve(D*VLon+(1-D)*VLoff, D*ICon+(1-D)*ICoff, VC,IL);
VC=simplify(solution.VC)
IL=simplify(solution.IL)
ILM = ((n3/n1)^2*D^2*Vg)/R
Mid=VC/Vg;



%valorile pulsatiilor varf la varf
dILM=simplify((D*Vg)/(LM*fs)); pretty(dILM)
dIL=simplify((1-D)*VC/(L*fs)); pretty(dIL)
dVC=simplify((1-D)*VC/(8*C*L*fs^2)); pretty(dVC)


%solicitari in tensiune si curent
D=M*(n3/n1); Vg=Vo/M; R=Vo^2/Po;
VC=Vo; ILM=simplify(eval(ILM));

VQ=simplify(Vg+(n1/n2)*Vg),      IQmed=simplify(D*(n3/n1)*IL),         IQrms=simplify(sqrt(D)*(n3/n1)*IL),
VD1=simplify(VLMoff*(n2/n1)+Vg), ID1med=simplify(D*(1/2)*(n1/n2)*ILM), ID1rms=simplify(sqrt(D)*(1/2)*(n1/n2)*ILM),
VD2=simplify(-VLMon*(n3/n1));    ID2med=simplify(D*IL);                ID2rms=simplify(sqrt(D)*IL);
VD3=simplify(VLMoff*(n3/n1)),    ID3med=simplify((1-D)*IL),            ID3rms=simplify(sqrt(1-D)*IL),




Vgmin=24; Vgmax=28; Vo=9; dVo=100e-3; Pomin=10; Pomax=20; fs=80e3; n1=1; n2=1;
Al=3950e-9;l=97e-3;Hmax=25;
D=0.46;
Mmin=Vo/Vgmax
Mmax=Vo/Vgmin
M=Mmax,
n3max=Mmax*n1/D, 
n3min=Mmin*n1/D,
n3=0.8
Lmin=((4*Vo^2)*(1-(M/n3))/(Pomax*fs)),
Lmax=((4*Vo^2)*(1-(M/n3))/(Pomin*fs)),
L=Lmax, 
N1=Vo/((n3/n1)*Al*fs*l*Hmax),
LM=N1^2*Al,
L2=LM,
L3=(n3/n1)^2*LM,
VC=(D*Vgmax*n3)/n1
C=((1-D)*VC)/(8*L*fs^2*dVo),
Rmax=(Vo^2)/Pomin,
Rmin=(Vo^2)/Pomax,


VQmax = (Vo*(n1 + n2))/(Mmin*n2),                
VQmin = (Vo*(n1 + n2))/(Mmax*n2), 
IQmedmax =(D*Mmax*Vgmax*n3^3)/(Rmin*n1^3),       
IQmedmin =(D*Mmin*Vgmin*n3^3)/(Rmax*n1^3),
VD1max=(Vo/Mmax) - Vgmax,                         
VD1min = (Vo/Mmax)-Vgmax,
ID1medmax=(Mmax*Vo*n3^2)/(2*LM*fs*n1*n2),          
ID1medmin= (Mmin*Vo*n3^2)/(2*LM*fs*n1*n2),
VD2max= -(Vgmin*n3)/n1;                            
VD2min= -(Vgmax*n3)/n1;
ID2medmax= (D*Mmax*Vgmax*n3^2)/(Rmin*n1^2);        
ID2medmin= (D*Mmin*Vgmin*n3^2)/(Rmax*n1^2);
VD3max= -(Vgmin*n3)/n2;                            
VD3min= -(Vgmax*n3)/n2;
ID3medmax=(D*Vgmax*n3*(n1 - Mmax*n3))/(Rmin*n1^2), 
ID3medmin=(D*Vgmax*n3*(n1 - Mmin*n3))/(Rmax*n1^2); 



%factor umplere punct 11
Vgmin=24; Vgmax=28; Pomin=10; Pomax=20; fs = 80e3; Vo=9; dVo=100e-3;
Ron=0.55; VD1=0.9; VD2=0.9; VD3= 0.9; RC=1.7;
Dmin=0.3; Dmax=0.7;
Dstart = (Dmin+Dmax)/2




































