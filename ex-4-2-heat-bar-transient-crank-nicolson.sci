//==============================================================================
//Example 4-2: Temperature evolution in a bar over time
//Implicit Crank-Nicolson Scheme
//==============================================================================
//
clear
//Spatial discretization
dx=0.1;
L=1;
np=L/dx+1;
X=[0:dx:L];
//Temporal discretization
t0=0;
tf=100000;
dt=100;
nt=tf/dt;
//Initialization of variables and parameters
npi=np-2;
FI=zeros(nt,np);
FI_an=zeros(nt,np);
M=zeros(npi,npi);
F=zeros(npi,1);
//
alpha=1.268e-05;
d=alpha*dt/dx^2;
//BC (boundary conditions)
FI(:,1)=20;
FI(:,np)=20;
//IC (initial conditions)
FI(1,:)=100;
//
F=FI(1,2:npi);
//System of equations
for i=2:npi-1
    M(i,i-1:i+1)=[-d 2*(1+d) -d];
end
M(1,1:2)=[2*(1+d) -d];
M(npi,npi-1:npi)=[-d 2*(1+d)];
//Results
Inv_M=M^-1;
dp=1000;
set(gca(),"auto_clear","off")
gca().grid=[1 1 1]
for it=2:nt
    F(2:8)=d*FI(it-1,2:8)+2*(1-d)*FI(it-1,3:9)+d*FI(it-1,4:10);
    F(1)=  d*FI(it-1,1) +2*(1-d)*FI(it-1,2)+ d*FI(it-1,3)+d*FI(it,1);
    F(npi)=d*FI(it-1,11)+2*(1-d)*FI(it-1,10)+d*FI(it-1,9)+d*FI(it,11);
    FI(it,2:10)=F*Inv_M;
    t=t0+dt*it;
    //Exact solution
    for i=0:9
        FI_an(it,:)=FI_an(it,:)+4*80/%pi*(1/(2*i+1)*exp(-alpha*(2*i+1)^2*%pi^2*t/L^2).*sin((2*i+1)*%pi*X/L));
    end
    FI_an(it,:)=FI_an(it,:)+20;
    if (t/dp-int(t/dp))==0
       //Temperature distribution vs. time
       plot(X,FI(it,:),'-k')
       //Relative error (%) between exact and approximate solution
       //plot(X,(FI_an(it,:)-FI(it,:))/max(FI_an(it,:))*100,'-k')
    end
end
fs=3;
fontsize=fs;
xlabel('Dimensionless length [x/L]');
//Temperature distribution vs. time
ylabel("Temperature [°C]");
title('Temperature Distribution vs Time - Implicit Crank-Nicolson Scheme')
//Relative error (%) between exact and approximate solution
//ylabel("Relative error [%]");
//legend('dt=100 [s] ; d=0.1268',[3])
//title('Relative Error [%] - Implicit Crank-Nicolson Scheme - Exact Solution')
