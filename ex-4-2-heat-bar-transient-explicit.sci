//==============================================================================
//Example 4-2: Temperature evolution in a bar over time
//Explicit Scheme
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
FI=zeros(nt,np);
FI_an=zeros(nt,np);
alpha=1.268e-05;
d=alpha*dt/dx^2;
//BC (boundary conditions)
FI(:,1)=20;
FI(:,np)=20;
//IC (initial conditions)
FI(1,:)=100;
dp=1000;
set(gca(),"auto_clear","off")
gca().grid=[1 1 1]
for it=2:nt
   for ix=2:np-1
        FI(it,ix)=FI(it-1,ix)+d*(FI(it-1,ix+1)-2*FI(it-1,ix)+FI(it-1,ix-1));
   end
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
title('Temperature Distribution vs Time - Explicit Scheme')
//Relative error (%) between exact and approximate solution
//ylabel("Relative error [%]");
//legend('dt=100 [s] ; d=0.1268')
//title('Relative Error [%] - Explicit Scheme - Exact Solution')
