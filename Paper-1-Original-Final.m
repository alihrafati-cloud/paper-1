
%%% The codes of "Geometrical Modelling of Neuronal Clustering and Development"
%%%% Author: Ali H.Rafati

%%%%%%%%%%%%%% Quadratic Lagrange Interpolation 
% Fig.1.B
clc
clear
x=8:0.01:12;
x0=8.8
x1=9.8
x2=10.9
L0=(x-x1).*(x-x2)/(x0-x1).*(x0-x2)
L1=(x-x0).*(x-x2)/(x1-x0).*(x1-x2)
L2=(x-x0).*(x-x1)/(x2-x0).*(x2-x1)
p=L0*log(x0)+L1*log(x1)+L2*log(x2) 
xlabel('X') 
hold on
ylabel('Y')
hold on
xline(8.8,'--r');
hold on
xline(9.8,'--r');
hold on
xline(10.9,'--r');
hold on
y0 = yline(0,'--','y = 0','LineWidth',3)
hold on
y1 = yline(1,'--','y = 1','LineWidth',3)
hold on
plot(x,L0,'DisplayName','L0')
title('Quadratic Lagrange Interpolation')
hold on
plot(x,L1,'DisplayName','L1')
hold on
plot(x,L2,'DisplayName','L2')
hold off

%%%%%%%%%%%%%% The Effect of Surface on the Line
% Fig.3.(A,B,C)
clc
clear
% The surface that functioning as a groups of neuronal surface
syms X Y Z r theta phi i j k Ri Rj Rk dd1 dd2 dd3
[X,Y] = meshgrid(-2*pi:pi/10:2*pi,-2*pi:pi/10:2*pi); 
Z= (cos(X).*cos(Y)- cos(X).*sin(Y))
[U,V,W] = surfnorm(Z);
% The Line functioning as a branch between two neurons
r=linspace(.3,6,41);
t=linspace(0,2.*pi,41);
phi=linspace(0,2.*pi,41);
t=phi;
Ri= r.*cos(t).*sin(t)
Rj=r.*sin(t).*sin(t)
Rk=r.*cos(t)
% only d1=r ,d2=t and d3=t
% d1=@(r,t) cos(t).*sin(t)
% d2=@(r,t) 2.*r.*cos(t).*sin(t)
% d3=@(r,t) -r.*sin(t)
% but diff=r,t; diff=r,t; diff=r,t
dd1= (cos(t).^2 - sin(t).^2)
dd2= 2.*cos(t).*sin(t)
dd3= -sin(t)
% d1=@(r,t) -r.*sin(t).*sin(t)
% d2=@(r,t) r.*cos(t).*sin(t)
% d3=cos(t)
%  dt1=(d1).*sin(t)
%  dt2=(d2).*sin(t)
%  dt3=(d3).*sin(phi)
[V1 D]=eig(U)
UL=D.*eye(41)
NU=diag(UL)
%%%
[V1 D]=eig(V)
VL=D.*eye(41)
NV=diag(VL)
%%%
[V1 D]=eig(W)
WL=D.*eye(41)
NW=diag(WL)
%%% 
NU2=(real(NU))' 
NV2=(real(NV))'
NW2=(real(NW))'
Rii=(NU2).*Ri
Rjj=(NV2).*Rj
Rkk=(NW2).*Rk

%%%
tiledlayout(2,2);
ax1 = nexttile;
plot3(ax1,Ri,Rj,Rk,'r')
hold on
quiver3(X,Y,Z,U,V,W,'black')
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
grid on
axis equal
title('3.A')
%%%
ax2 = nexttile;
plot3(ax2,Ri,Rj,Rk,'r')
  hold on
   quiver3(Ri,Rj,Rk,dd1,dd2,dd3,'r')
hold on
quiver3(X,Y,Z,U,V,W,'black')
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
 grid on
axis equal
title('3.B')
%%%
ax3 = nexttile;
plot3(ax3,Ri,Rj,Rk,'r')
 quiver3(Rii,Rjj,Rkk,dd1,dd2,dd3,'b')
  hold on
   quiver3(Ri,Rj,Rk,dd1,dd2,dd3,'r')
hold on
quiver3(X,Y,Z,U,V,W,'black')
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
 grid on
axis equal
 title('3.C')
%%%%%%%%%%%%%%

% Fig3.D
clc
clear
syms r s t Ri Rj Rk dd1 dd2 dd3 ddd1 ddd2 ddd3 X Y Z XX YY ZZ X2 Y2 Z2 V  X2 Y2 Z2 Z DDEq DDDEq MatrixEq A B landa1 landa2 landa3 Ri Rj Rk dd1 dd2 dd3 ddd1 ddd2 ddd3
[X,Y] = meshgrid(-2*pi:pi/10:2*pi,-2*pi:pi/10:2*pi);
%Z = diff(F,r,theta,phi)
Z= (cos(X).*cos(Y)- cos(X).*sin(Y))
DDEq= cos(Y).*sin(X) + sin(X).*sin(Y) 
DDDEq= cos(X).*cos(Y) - cos(X).*sin(Y)
[U,V,W] = surfnorm(Z);
%%%%% The Line
 r=linspace(.3,6,41);
 t=linspace(0,2.*pi,41);
 phi=linspace(0,2.*pi,41);
 %%%%%%% 
Ri= r.*cos(t).*sin(phi)
Rj=r.*sin(t).*sin(phi)
Rk=r.*cos(phi)
%%%%%%%%%% only d1=r ,d2=t and d3=t
% d1=@(r,t) cos(t).*sin(t)
% d2=@(r,t) 2.*r.*cos(t).*sin(t)
% d3=@(r,t) -r.*sin(t)
%%%%%%%%%% but diff=r,t; diff=r,t; diff=r,t
dd1= (cos(t).^2 - sin(t).^2)
dd2= 2.*cos(t).*sin(t)
dd3= -sin(t)
% d1=@(r,t) -r.*sin(t).*sin(t)
% d2=@(r,t) r.*cos(t).*sin(t)
% d3=cos(t)
%  dt1=(d1).*sin(t)
%  dt2=(d2).*sin(t)
%  dt3=(d3).*sin(phi)
%%%%% ddd1=diff(Ri,r,t,t), ddd2=diff(Rj,r,t,t),ddd3=diff(Rk,r,t,t); 
ddd1 = -4.*cos(t).*sin(t)
ddd2 = 2.*cos(t).^2 - 2.*sin(t).^2
ddd3 = -cos(t)
%%%%%%%%%%
[V1 D]=eig(U)
UL=D.*eye(41)
NU=diag(UL)
%%%%%%%%%
[V1 D]=eig(V)
VL=D.*eye(41)
NV=diag(VL)
%%%%%%%%%%
[V1 D]=eig(W)
WL=D.*eye(41)
NW=diag(WL)
%%%%%%%%%%% 
landa1=(real(NU))' 
landa2=(real(NV))'
landa3=(real(NW))'

%%%%%%%  
XX=ones(41,1);
YY=ones(41,1);
ZZ=ones(41,1);
%%%%%%% The ones multiply the matrix to make them ready for multiplication.!!
A=[Ri.*XX Rj.*YY  Rk.*ZZ; dd1.*XX dd2.*YY dd3.*ZZ; ddd1.*XX ddd2.*YY ddd3.*ZZ];
B=([Z.*landa1 ;  DDEq.*landa2 ;  DDDEq.*landa3])

%%%%% To change the matrix by adding the zeros
ZZB=zeros(123,82);
B2=cat(2,B,ZZB);
%%%[XR,R1]=linsolve(A,B)
dA = decomposition(A,'qr'); %%% We use it when decomposition(A) gives error singular
Result = dA\B; %%%%% B has changed, we use ZZB=zeros(123,82);  B2=cat(2,B,ZZB); to exent the matrix to match dimentions.!! In case requested
XX=Result(42,:);
YY=Result(57,:);
ZZ=Result(123,:);
%%%%%%% Here I multiply to 10.^20 and take log to be able to implement very small numbers to be viewed by the plot.
XX=real(log(XX.*(10.^20)));
YY=real(log(YY.*(10.^20)));
ZZ=real(log(ZZ.*(10.^20)));
%%%%%%%%
quiver3(Ri,Rj,Rk,dd1,dd2,dd3,'r')
hold on
quiver3(Ri,Rj,Rk,XX,YY,ZZ,'b')
hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
 grid on
 axis equal
%%%%%%%%%%%%%%

% Fig.5    % Only the cone and Fractal Cylinder, the other objects is found in 6

clc
clear
clear functions
syms s t r 
r=.7
[s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
%  X = taylor(r.*cos(s).*sin(t));
X=(r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t
%  Y = taylor(r.*sin(s).*sin(t));
Y=(r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t
%  Z = taylor(r.*cos(t));
Z=(r.*t.^4)./24 - (r.*t.^2)./2 + r
%  ZX=real(zeta(X))
 ZX=(real(log(zeta(((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)))));
%   ZY=real(zeta(Y))
 ZY=(real(log((zeta(((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t))))));
  %ZZ=real(zeta(Z))
  ZZ = (real(log((zeta(((r.*t.^4)./24 - (r.*t.^2)./2 + r))))));
h1=surf(X,Y,Z)
hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
 figure
 surf(ZX,ZY,ZZ)
hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
%%%%%%%%%%%%
%%%%%%%%%%%%%%
%%%%%%%%%%%%%%

% Fig.6
%%% Fig.6.A,B
% Set "r", however, you can set other numbers and compare the changes!
  % Fig.6.A ## r=0.3,
  % Fig.6.B## r=0.004
clc
clear
clear functions
syms s t r 
r=.3
[s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
%  X = taylor(r.*cos(s).*sin(t));
 X=(r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t
%  Y = taylor(r.*sin(s).*sin(t));
 Y=(r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t
%  Z = taylor(r.*cos(t));
Z=(r.*t.^4)./24 - (r.*t.^2)./2 + r
%  ZX=real(zeta(X))
 ZX=((real((zeta(exp((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)).^2))).^(-1)).*(r.*cos(s).*sin(t));
%   ZY=real(zeta(Y))
 ZY=((real(((zeta(exp((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t)).^2)))).^(-1)).*(r.*sin(s).*sin(t));
  %ZZ=real(zeta(Z))
  ZZ = ((real(((zeta(exp((r.*t.^4)./24 - (r.*t.^2)./2 + r)).^2)))).^(-1)).*(r.*cos(t));
 h2=surf(ZX,ZY,ZZ)
 hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
%To generte the pdf file
%  set(gca, 'color', 'none');
%  exportgraphics(gca,'plot2.pdf','BackgroundColor','none')
%%%%%%%%%%%%
%%%%%%%%%%%%%%%
%%% Fig.6.C
 
clc
clear
clear functions
syms s t r 
[p]= meshgrid(-2.*pi:pi./20:2.*pi);
 r=-exp((sin(p).^2).*(cos(p).^2)) %%%% That is to genarte the sphere-like !!!
[s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
%  X = taylor(r.*cos(s).*sin(t));
 X=(r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t
%  Y = taylor(r.*sin(s).*sin(t));
 Y=(r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t
%  Z = taylor(r.*cos(t));
Z=(r.*t.^4)./24 - (r.*t.^2)./2 + r
%  ZX=real(zeta(X))
 ZX=((real((zeta(exp((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)).^2))).^(-1)).*(r.*cos(s).*sin(t));
%   ZY=real(zeta(Y))
 ZY=((real(((zeta(exp((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t)).^2)))).^(-1)).*(r.*sin(s).*sin(t));
  %ZZ=real(zeta(Z))
  ZZ = ((real(((zeta(exp((r.*t.^4)./24 - (r.*t.^2)./2 + r)).^2)))).^(-1)).*(r.*cos(t));
 h2=surf(ZX,ZY,ZZ)
  hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
%To generte the pdf file
%  set(gca, 'color', 'none');
%  exportgraphics(gca,'plot2.pdf','BackgroundColor','none')

%%%%%%%%%%%
% Fig.6.D
clc
clear
clear functions
syms s t r 
% 0.6 <r <0.9 behaves similar(pyramidal) but above/below behaves differently!
 r=.8;
[s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
X = r.*cos(s).*sin(t);
Y = r.*sin(s).*sin(t);
Z = r.*cos(t);
ZX=zeta(X)
ZY=zeta(Y)
ZZ=zeta(Z)
surf(ZX,ZY,ZZ)
hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off

%%%%%%%%%%%
%%%%%%%%
% Fig.7.B The Neuronal Cluster
clc
clear
r = 2*rand(500,1) - 1; 
s = linspace(0,2.*pi,500); 
t= linspace(0,2.*pi,500);
x=r.*cos(s).*sin(t);
y=r.*sin(s).*sin(t);
z= r.*cos(t);
v1 = (x.^2).*(y.^2).*(z).*exp(-x.^2).*exp(-y.^2).*exp(-z.^2).*1./exp(-x.^2-y.^2-z.^2).^(-1)-1;
d = -10:0.05:10;
[xq,yq,zq] = meshgrid(d,d,0);
figure
v1q = griddata(x,y,z,v1,xq,yq,zq);
surf(xq,yq,v1q)
hold on
r = r;
s = s; 
t= t;
x=r.*cos(s).*sin(t);
y=r.*sin(s).*sin(t);
z= -(r.*cos(t));
v2 = (x.^2).*(y.^2).*(z).*exp(-x.^2).*exp(-y.^2).*exp(-z.^2).*1./exp(-x.^2-y.^2-z.^2).^(-1)-1;
d = -10:0.05:10;
[xq,yq,zq] = meshgrid(d,d,0);
%%%
v2q = griddata(x,y,z,v2,xq,yq,zq);
surf(xq,yq,v2q)
hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off

%%%%%%%%%%%
% Fig.7.C The Neuronal Cluster Gradient
clc
clear
syms r s t x y z a b c 
x= r.*cos(s).*sin(t);
y= r.*sin(s).*sin(t);
z= r.*cos(t);
f=  (x.^2).*(y.^2).*(z).*exp(-x.^2).*exp(-y.^2).*exp(-z.^2).*1./exp(-x.^2-y.^2-z.^2).^(-1)-1;
g = gradient(f,[r,s,t])
a = (2*rand(20,1) - 1); 
b = (linspace(0,2.*pi,20))';
c= (linspace(0,2.*pi,20))';
%%%
[X, Y, Z] = meshgrid(a,b,c)
G1 = subs(g(1),[r s t],{X,Y,Z});
G2 = subs(g(2),[r s t],{X,Y,Z});
G3 = subs(g(3),[r s t],{X,Y,Z});
figure
quiver3(X,Y,Z,G1,G2,G3,'b') 
hold on
x= r.*cos(s).*sin(t);
y= r.*sin(s).*sin(t);
z= -(r.*cos(t));
f2=  (x.^2).*(y.^2).*(z).*exp(-x.^2).*exp(-y.^2).*exp(-z.^2).*1./exp(-x.^2-y.^2-z.^2).^(-1)-1;
g = gradient(f2,[r,s,t])
a = (2*rand(20,1) - 1); 
b = (linspace(0,2.*pi,20))';
c= (linspace(0,2.*pi,20))';
[X, Y, Z] = meshgrid(a,b,c);
G1 = subs(g(1),[r s t],{X,Y,Z});
G2 = subs(g(2),[r s t],{X,Y,Z});
G3 = subs(g(3),[r s t],{X,Y,Z});
quiver3(X,Y,Z,G1,G2,G3,'b') 
hold on
xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off

%%%%%%%
%%%%%%%%%
% Figure-8.2 
% The Van der Pol plots, 

clc
clear
%%% y´´-m.*(1-(y.^2))y´+y=0; dy2./dy1=m.*(1-(y1.^2))-(y1./y2)=k; dy2./dy1=k; ya=y1 & yaa=y2=(y1./(m.*(1-(y1.^2))-k)
m=1 % ranges 1:4
ya=-5:.2:5
for k=[-5,-1, 0,1] %m=1
    yaa=ya./(m.*(1-ya.^2)-k)
   hold on
   plot(ya,yaa)
   hold off
   axis equal
   xlim([-5 5])
   ylim([-5 5])
   title("m=1")
 end

 hold on
 figure

clc
clear
m=.1
ya=-5:.25:5
for k=[-5,-1,-0.5,0.1,.25,1] %m=.1
      yaa=(ya./(m.*(1-ya.^2)-k))
   hold on
   plot(ya,yaa)
   hold off
   axis equal
   xlim([-5 5])
   ylim([-5 5])
title("m=.1")
 end
 hold off
%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%
%%%%%%% 
% 8.3.1 Pyrmaidal and Van der Pol
clc
clear
clear functions
syms s t r k 
r=.3
m=.1 %k(1)
M=1  %k(2)
    for k=[-5,-2,-1.2,0.75,.3,1; -5,-1, .1,.7,.8 .97 ] % m=.1, k(1)
 [s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
% %  X = taylor(r.*cos(s).*sin(t));
%  %X=((r.*cos(s).*t.^5)./120) - ((r.*cos(s).*t.^3)./6) + r.*cos(s).*t
% %  Y = taylor(r.*sin(s).*sin(t));
%  %Y=((r.*sin(s).*t.^5)./120) - ((r.*sin(s).*t.^3)./6) + r.*sin(s).*t
% %  Z = taylor(r.*cos(t));
%   %Z=((r.*t.^4)./24) - ((r.*t.^2)./2) + r
% 
% %  ZX=real(zeta(X))
  yZX=((real((zeta(exp((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)).^2))).^(-1)).*(r.*cos(s).*sin(t));
 FX= yZX./(M.*(1-yZX.^2)-k(2))
 %FX=(-m.*((yZX.^2)-1).*k(1)-yZX) 
 % ZY=real(zeta(Y))
  yZY=((real(((zeta(exp((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t)).^2)))).^(-1)).*(r.*sin(s).*sin(t));
  FY=yZY./(M.*(1-yZY.^2)-k(2))
 %FY=(-m.*((yZY.^2)-1).*k(1)-yZY) 
% %ZZ=real(zeta(Z)) % If we add sin(t) inside the zeta, we will have
 % growth of dendrites!!!
   yZZ = ((real(((zeta(exp((r.*t.^4)./24 - (r.*t.^2)./2 + r)).^2)))).^(-1)).*(r.*cos(t));
  FZ=yZZ./(M.*(1-yZZ.^2)-k(2))
 %FZ=(-m.*((yZZ.^2)-1).*k(1)-yZZ) 
  hold on
 figure
  h2=surf(FX,FY,FZ)
 hold off
 xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
%xlim([-5 5])
%     ylim([-5 5])
%   zlim([-5 5])
grid on
%axis equal
    end
  %%%%%%
  %%% Fig.8.3.1
% Pyramidal and Laplacian
clc
clear
clear functions
syms s t r
m=.1 %k(1)
M=1  %k(2)
Dif2=zeros(5,5,5);

    for k=[-5,-2,-1.2,0.75,.3,1; -5,-1, .1,.7,.8 .97 ] % m=.1, k(1)
 
% %  X = taylor(r.*cos(s).*sin(t));
%  %X=((r.*cos(s).*t.^5)./120) - ((r.*cos(s).*t.^3)./6) + r.*cos(s).*t
% %  Y = taylor(r.*sin(s).*sin(t));
%  %Y=((r.*sin(s).*t.^5)./120) - ((r.*sin(s).*t.^3)./6) + r.*sin(s).*t
% %  Z = taylor(r.*cos(t));
%   %Z=((r.*t.^4)./24) - ((r.*t.^2)./2) + r
% 
% %  ZX=real(zeta(X))
  yZX=((1.*((zeta(exp((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)).^2))).^(-1)).*(r.*cos(s).*sin(t));
 FX= yZX./(M.*(1-yZX.^2)-k(2)) % F1
 %FX=(-M.*((yZX.^2)-1).*k(2)-yZX) % F2
 % ZY=real(zeta(Y))
  yZY=((1.*(((zeta(exp((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t)).^2)))).^(-1)).*(r.*sin(s).*sin(t));
  FY=yZY./(m.*(1-yZY.^2)-k(1))
 %FY=(-M.*((yZY.^2)-1).*k(2)-yZY) 
% %ZZ=real(zeta(Z)) % If we add sin(t) inside the zeta, we will have
 % growth of dendrites!!!
   yZZ = ((1.*(((zeta(exp((r.*sin(t).^4)./24 - (r.*sin(t).^2)./2 + r)).^2)))).^(-1)).*(r.*cos(t));
  FZ=yZZ./(M.*(1-yZZ.^2)-k(2))
 %FZ=(-M.*((yZZ.^2)-1).*k(2)-yZZ) 

 %%%%
 V0=[yZX,yZY,yZZ]
 V1 = [FX,FY,FZ];
 vars = [r s t];
%Compute Vector Laplacian of Vector Field### Dont use! Just a sample!!
%∇2V=∇(∇⋅V)−∇×(∇×V)
 %gg=(gradient(divergence(gradient(divergence(V,vars)) - curl(curl(V,vars),vars),vars),vars))
 gg0=(gradient(divergence(V0,vars),vars) - curl(curl(V0,vars),vars))
 gg1=(gradient(divergence(V1,vars),vars) - curl(curl(V1,vars),vars))
 
 %%%%%%% r= .3:.04:.46
 [X, Y, Z]= meshgrid(.3:.04:.46,-2.*pi:pi./1.2:2.*pi,-2.*pi:pi./1.2:2.*pi);
 %%%%%%
 

   GG01 = double(subs(gg0(1),[r s t],{X,Y,Z}))
   GG02 = double(subs(gg0(2),[r s t],{X,Y,Z}))
   GG03 = double(subs(gg0(3),[r s t],{X,Y,Z}))
   %%%%%%%%%%%%%%%
   GG11 = double(subs(gg1(1),[r s t],{X,Y,Z}))
   GG12 = double(subs(gg1(2),[r s t],{X,Y,Z}))
   GG13 = double(subs(gg1(3),[r s t],{X,Y,Z}))
   
 %%%%%%%%%%%%%%%%%%%%
% Dif=[GG11-GG01,GG12-GG02,GG13-GG03]
Dif2=Dif2+sqrt((GG11-GG01).^2+(GG12-GG02).^2+(GG13-GG03).^2);

  hold on
 %figure       %%%% alltogether without/with one by one 
 quiver3(X,Y,Z,GG11,GG12,GG13)
  hold off
  xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
grid on
axis equal 
title('Laplacian: F1 M.i+m.j+M.k')  % change it accordingly
    end  

    DGGT=Dif2./6 % Total Dif mean of 6K
figure
   hist(DGGT)
   xlabel('Difference of Lvf')
   hold on
ylabel('Frequncy')
A=reshape(DGGT,[125,1]) % mean of all values in one column
B= A(~isnan(A)) % remove nan
MeanF= mean(B)

%%%%%%%%%%%%
% Fig.8.3.2:
% Spherical and Van der Pol
clc
clear
clear functions
syms s t r 
 m=.1 %k(1)
M=1  %k(2)

for k=[-5,-2,-1.2,0.75,.3,1;-5,-1, .1,.7,.8 .97 ] 
[p]= meshgrid(-2.*pi:pi./20:2.*pi);
 r=exp(-((sin(p).^2).*(cos(p).^2)))./exp((-(sin(p).^2)-(cos(p).^2))) %%%% That is to genarte the sphere-like !!!
 [s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
%  X = taylor(r.*cos(s).*sin(t));
 %X=((r.*cos(s).*t.^5)./120) - ((r.*cos(s).*t.^3)./6) + r.*cos(s).*t
%  Y = taylor(r.*sin(s).*sin(t));
 %Y=((r.*sin(s).*t.^5)./120) - ((r.*sin(s).*t.^3)./6) + r.*sin(s).*t
%  Z = taylor(r.*cos(t));
%Z=((r.*t.^4)./24) - ((r.*t.^2)./2) + r
%  ZX=real(zeta(X))
 yZX=-(sin(t)).*sin((real((zeta(exp((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)).^2))).^(-1)).*(r.*cos(s).*sin(t));
FX= yZX./(M.*(1-yZX.^2)-k(2))
 %FX=(-M.*((yZX.^2)-1).*k(2)-yZX) 
% ZY=real(zeta(Y))
 yZY=-(sin(t)).*sin((real(((zeta(exp((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t)).^2)))).^(-1)).*(r.*sin(s).*sin(t));
 FY=yZY./(M.*(1-yZY.^2)-k(2))
  %FY=(-M.*((yZY.^2)-1).*k(2)-yZY)
 %ZZ=real(zeta(Z)) 
  yZZ =-(sin(t)).*(sin(real(((zeta(exp((r.*t.^4)./24 - (r.*t.^2)./2 + r)).^2))).^(-1)).*(r.*cos(t)));
   FZ=yZZ./(M.*(1-yZZ.^2)-k(2))
   %FZ=(-M.*((yZZ.^2)-1).*k(2)-yZZ)

   hold on
%figure
 h2=surf(FX,FY,FZ)
hold off
 xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
grid on
%  xlim([-5 5])
%     ylim([-5 5])
%   zlim([-5 5])
%    axis equal
%  
  end

%%%%%%%%%%%% Fig.8.3.2
% Spherical & Laplacian 

clc
clear
clear functions
syms s t r p
m=.1 %k(1)
M=1  %k(2)
Dif2=zeros(5,5,5);
   for k=[-5,-2,-1.2,0.75,.3,1; -5,-1, .1,.7,.8 .97 ] % m=.1, k(1)
 %[p]= meshgrid(-2.*pi:pi./20:2.*pi);
  r=exp(-((sin(p).^2).*(cos(p).^2)))./exp((-(sin(p).^2)-(cos(p).^2))) %%%% That is to genarte the sphere-like !!!
 % [s,t]= meshgrid(-2.*pi:pi./20:2.*pi, -2.*pi:pi./20:2.*pi);
% %  X = taylor(r.*cos(s).*sin(t));
%  %X=((r.*cos(s).*t.^5)./120) - ((r.*cos(s).*t.^3)./6) + r.*cos(s).*t
% %  Y = taylor(r.*sin(s).*sin(t));
%  %Y=((r.*sin(s).*t.^5)./120) - ((r.*sin(s).*t.^3)./6) + r.*sin(s).*t
% %  Z = taylor(r.*cos(t));
% %Z=((r.*t.^4)./24) - ((r.*t.^2)./2) + r
% %  ZX=real(zeta(X))
  yZX=-(sin(t)).*sin((real((zeta(exp((r.*cos(s).*t.^5)./120 - (r.*cos(s).*t.^3)./6 + r.*cos(s).*t)).^2))).^(-1)).*(r.*cos(s).*sin(t));
 FX= yZX./(M.*(1-yZX.^2)-k(2))   % F1
%FX=(-M.*((yZX.^2)-1).*k(2)-yZX) % F2
% % ZY=real(zeta(Y))
%%% I have put 3 sin(t)
  yZY=-(sin(t)).*sin((real(((zeta(exp((r.*sin(s).*t.^5)./120 - (r.*sin(s).*t.^3)./6 + r.*sin(s).*t)).^2)))).^(-1)).*(r.*sin(s).*sin(t));
 FY=yZY./(M.*(1-yZY.^2)-k(2))
%FY=(-M.*((yZY.^2)-1).*k(2)-yZY)
%  %ZZ=real(zeta(Z)) 
   % I have inserted sin(t) in zeta!!
  yZZ =-(sin(t)).*(sin(real(((zeta(exp((r.*sin(t).^4)./24 - (r.*sin(t).^2)./2 + r)).^2))).^(-1)).*(r.*cos(t)));
   FZ=yZZ./(m.*(1-yZZ.^2)-k(1))
  %FZ=(-M.*((yZZ.^2)-1).*k(2)-yZZ)
%%%%%
 V0=[yZX,yZY,yZZ]
 V1 = [FX,FY,FZ];
 vars = [p s t];
%Compute Vector Laplacian of Vector Field### Dont use! Just a sample!!
%∇2V=∇(∇⋅V)−∇×(∇×V)
 %gg=(gradient(divergence(gradient(divergence(V,vars)) - curl(curl(V,vars),vars),vars),vars))
 gg0=(gradient(divergence(V0,vars),vars) - curl(curl(V0,vars),vars))
 gg1=(gradient(divergence(V1,vars),vars) - curl(curl(V1,vars),vars))
 
 % gg=gradient(V,vars)
% P2 = potential(V,vars)
%Pv2=vectorPotential(V,vars)
% Resultgg=subs(P2, [x y z], [0 0 0])
%[XX, YY, ZZ]= meshgrid(-2.*pi:pi:2.*pi)
% ResultPv2=double(subs(Pv2, [p s t], {XX, YY, ZZ}))
% x=.8;
% To remove the NAN, I pu them -(1.1).*pi:pi./2:(1.1).*pi!!!
 [X, Y, Z]= meshgrid(-2.*pi:pi:2.*pi,-(1.1).*pi:pi./2:(1.1).*pi,-(2).*pi:pi:(2).*pi);
%[X, Y, Z]= meshgrid(-(1.1).*pi:pi./4:(1.1).*pi)
%[X, Y, Z]= meshgrid(-2.*pi:pi:2.*pi);
 
   GG01 = double(subs(gg0(1),[p s t ],{X,Y,Z}))
   GG02 = double(subs(gg0(2),[p s t ],{X,Y,Z}))
   GG03 = double(subs(gg0(3),[p s t ],{X,Y,Z}))
   %%%%%%%%%%%%%%%
   GG11 = double(subs(gg1(1),[p s t ],{X,Y,Z}))
   GG12 = double(subs(gg1(2),[p s t ],{X,Y,Z}))
   GG13 = double(subs(gg1(3),[p s t ],{X,Y,Z}))
   

%%%%%%%%%%
%  Pv2=vectorPotential(V2,vars)
%  DD=divergence(V2,vars)
%  [XX, YY, ZZ]= meshgrid((-1.1).*pi:pi./2:(1.1).*pi)
%  ResultPv2=ResultPv2+double(subs(Pv2, [p s t], {XX, YY, ZZ}))
%  ResultDD=double(subs(DD, [p s t], {XX, YY, ZZ}))
 %%%%%%%%%%%%%%%%%%%%
% Dif=[GG11-GG01,GG12-GG02,GG13-GG03]
Dif2=Dif2+sqrt((GG11-GG01).^2+(GG12-GG02).^2+(GG13-GG03).^2)

%S1 = simplify(GG1,'IgnoreAnalyticConstraints',true,'Criterion','preferReal','Steps',100)
  hold on
 %figure 
 quiver3(X,Y,Z,GG11,GG12,GG13)
  hold off
  xlabel('X') 
hold on
ylabel('Y')
hold on
zlabel('Z')
hold off
grid on
axis equal 
title('Laplacian: F1 M.i+m.j+M.k')
% plot3(GG1,GG2,GG3)
  end  
DGGT=Dif2./6 % Total Dif mean of 6K
figure
   hist(DGGT)
   xlabel('Difference of Lvf')
   hold on
ylabel('Frequncy')
A=reshape(DGGT,[125,1]) % mean of all values in one column
B= A(~isnan(A)) % remove nan
MeanF= mean(B)
%%%%%%%%%%%%%%%%

