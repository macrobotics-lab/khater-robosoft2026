%% Parameters 
% Constants 
L = 0.125;
n = 50; 
h = L/n;
x = linspace(0,L,n);

EI = 1e-6;
Pcr = 8*pi^2*EI/L^2;
u1 = -1e-3;
u2 = 0e-3;
a1 = 1;
a3 = .8e5;
a4 = 6.e-2;
phimax = 0.9;
phimin = 0.4;

wo = 2e-2;
Vp = 7e-6*h;
S = 0.0005;
height = 2.8e-3;

rho = 1000;
etaN = 0e-3;
etaf = 5e-3;
zeta = 0.0;

U_iny = (u1*exp(-(x-L/4).^2/(S))+u2*exp(-(x-L*3/4).^2/(S)));
U_inx = (u1*(x-L/4).*exp(-(x-L/4).^2/(S))+u2*(x-L*3/4).*exp(-(x-L*3/4).^2/(S)))/rho;


%% Coupled Solve
u0 = zeros(n,1);
w0 = BeamSolve(n,h,EI,Pcr,U_iny,a3,zeros(1,n),a4,phimax, phimin,zeros(1,n));
N0 = 170/n*ones(n,1);

options = odeset('MaxOrder',2);


[t,u] = ode15s(@(t,u) systemRHS(t,u,n,x,Vp,wo,phimax,phimin,etaf,etaN,h,height, zeta,U_inx,a1,U_iny,EI,Pcr,a3,a4), [0 0.5e4' 1e7], [w0;u0;N0],options);

% Extract Variables 
w = u(:,1:n);
vel = u(:,(n+1):(2*n));
N = u(:,(2*n+1):end);
phi = Vp/(h*height)*N(end,:)./(w(end,:)+wo);

%% PDE Functions 
function dudt = systemRHS(t,u,n,x, Vp,wo,phimax,phimin,etaf,etaN,h,height, zeta,U_inx,a1,U_iny,EI,Pcr,a3,a4)
vel = u((n+1):(2*n));
N = u((2*n+1):end);

% Velocity Boundary condition 
vel(1) = 0; 
vel(end) = 0;

% Beam solution
w = BeamSolve(n,h,EI,Pcr,a1*U_iny,a3,zeros(1,n),a4,phimax,phimin, zeros(1,n));

delta = 10;
while (delta) >1e-2
     phi = Vp/(h*height)*N./(w+wo);
     gamma = CDS(vel,h);
     P = etaf*abs(gamma).*(phi./(phimax-phi)).^2;
     wnew = BeamSolve(n,h,EI,Pcr,a1*U_iny,a3,P',a4,phimax,phimin, phi');
 
     delta = abs(w-wnew)/abs(wnew);
     w = wnew;
end

dudt_w = (w-u(1:n));

% Velocity discretization

PressureTerm = CDS(P,h);
ViscTerm = CDS(CDS(vel,h),h);
forward  = FDS(vel,h);
backward = BDS(vel,h);
AdvectionTerm(vel<0) = vel(vel<0).*forward(vel<0);
AdvectionTerm(vel>=0) = vel(vel>=0).*backward(vel>=0);

SourceTerms = U_inx' -zeta*N.*vel;

dudt_u = -PressureTerm + etaf*ViscTerm - AdvectionTerm' + SourceTerms; 

% Velocity no update 
dudt_u(1) = 0;
dudt_u(end) = 0;

% N discretization 
j = N.*vel;
% No slope boundary condition - 5 point stencil
j(1) = 1/25*(48*j(2)-36*j(3)+16*j(4)-3*j(5)); 
j(end) = 1/25*(48*j(end-1)-36*j(end-2)+16*j(end-3)-3*j(end-4));

Fluxterm = CDS(j,h);

ArtVisc = CDS(CDS(j,h),h);

% N boundary no update 
Fluxterm(1) = 0;
Fluxterm(end) = 0;

dudt_N = - Fluxterm + etaN*ArtVisc;

dudt = [dudt_w;dudt_u; dudt_N];
end

% Beam Solver 

function w = BeamSolve(N,h,EI,Pcr,U_iny,a3,P,a4,phimax, phimin,phi) 

A = EI*CDSMatrix4(N)/h^4 + Pcr*CDSMatrix2(N)/12/h^2; 
b = U_iny + a3*P + a4*(phi-phimin);

% Boundary conditions 
% No displacement 
A(1,1) = 1;
b(1) = 0;
A(end,end) = 1;
b(end) = 0;

% No Slope - 1st order u(2) = u(1) = 0 
A(2,2) = 1;
b(2) = 0;
A(end-1,end-1) = 1;
b(end-1) = 0;

w = A\b';
end

% Helper Functions
function dx = CDS(x,h) % Central Difference Scheme

dx = zeros(size(x));
dx(3:end-2) = (x(1:end-4) - 8*x(2:end-3) + 8*x(4:end-1) - x(5:end))/(12*h); % CDS
dx(1:2) = (-25*x(1:2) + 48*x(2:3) - 36*x(3:4) + 16*x(4:5)-3*x(5:6))/(12*h); % FDS 
dx((end-1):end) = (25*x((end-1):end)-48*x((end-2):(end-1))+36*x((end-3):(end-2))-16*x((end-4):(end-3))+3*x((end-5):(end-4)))/(12*h); % BDS

end


function dx = FDS(x,h) % Forward Difference Scheme
dx = zeros(size(x));
dx(1:(end-4)) = (-25*x(1:(end-4)) + 48*x(2:(end-3)) - 36*x(3:(end-2)) + 16*x(4:(end-1))-3*x(5:end))/(12*h); % FDS
dx((end-3):end) = (25*x((end-3):end)-48*x((end-4):(end-1))+36*x((end-5):(end-2))-16*x((end-6):(end-3))+3*x((end-7):(end-4)))/(12*h);  %BDS
end

function dx = BDS(x,h) % Backwards Difference Scheme
dx = zeros(size(x));
dx(5:end) = (25*x(5:end) -48*x(4:(end-1)) + 36*x(3:(end-2)) - 16*x(2:(end-3)) +3*x(1:(end-4)))/(12*h); % BDS 
dx(1:4) = (-25*x(1:4)+48*x(2:5)-36*x(3:6)+16*x(4:7)-3*x(5:8))/(12*h); % FDS 
end

function A4 = CDSMatrix4(N) % Sparse Matrix for 4th Order CDS
pattern = [1 -4 6 -4 1];
w = size(pattern,2);
extent = floor(w/2);
A4 = spdiags(pattern, -extent:extent, N,N);
for i=1:extent
    A4(i,:) = zeros(1,N);
    A4(end-i+1,:) = zeros(1,N);
    A4(i,(1+i-1):(w+i-1)) = pattern; % FDS
    A4(end-i+1,(end-i-w+2):(end-i+1)) = pattern; % BDS
end
end

function A2 = CDSMatrix2(N) % Sparse Matrix for 2nd Order CDS
pattern = [-1,16,-30,16,-1];
endpattern = [35, -104, 114,-56,11];
w = size(pattern,2);
extent = floor(w/2);
A2 = spdiags(pattern, -extent:extent, N,N);
for i=1:extent
    A2(i,:) = zeros(1,N);
    A2(end-i+1,:) = zeros(1,N);
    A2(i,(1+i-1):(w+i-1)) = endpattern; % FDS
    A2(end-i+1,(end-i-w+2):(end-i+1)) = endpattern; % BDS
end
end

