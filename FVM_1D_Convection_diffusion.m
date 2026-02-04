clc;
clear;

N     = input('Enter number of nodes N: ');
Pe    = input('Enter cell Peclet number Pe: ');

L     = 1;            %  length
Gamma = 0.1;          % Diffusion coefficient

phi0 = 1;             % Left boundary value
phiL = 0;             % Right boundary value

dx = L / N;
x  = linspace(dx/2, L-dx/2, N)';

%% Define Peclet

rho_u = Pe * Gamma / dx;   % rho*u calculated from Pe
F = rho_u;                 % Convective flux
D = Gamma / dx;            % Diffusive conductance

%%  Central Differencing Scheme

Acd = zeros(N,N);
bcd = zeros(N,1);

for i = 2:N-1
    aW = D + F/2;
    aE = D - F/2;
    aP = aW + aE;

    Acd(i,i-1) = -aW;
    Acd(i,i)   =  aP;
    Acd(i,i+1) = -aE;
end

% Left boundary
Acd(1,1) = (D - F/2) + (2*D +F);
Acd(1,2) = -(D - F/2);
bcd(1)   = (2*D + F)*phi0;

% Right boundary
Acd(N,N)   = (D + F/2) + (2*D - F);
Acd(N,N-1) = -(D + F/2);
bcd(N)     = 2*D*phiL;

phi_cd = mldivide(Acd,bcd);

%% Upwind Scheme

Aup = zeros(N,N);
bup = zeros(N,1);

for i = 2:N-1
    aW = D + max(F,0);
    aE = D + max(-F,0);
    aP = aW + aE;

    Aup(i,i-1) = -aW;
    Aup(i,i)   =  aP;
    Aup(i,i+1) = -aE;
end

% Left boundary
Aup(1,1) = D + max(-F,0) + 2*D + F;
Aup(1,2) = -(D + max(-F,0));
bup(1)   = (2*D + max(F,0))*phi0;

% Right boundary
Aup(N,N)   = D + max(F,0) + 2*D;
Aup(N,N-1) = -(D + max(F,0));
bup(N)     = 2*D*phiL;

phi_up = mldivide(Aup,bup);

%% Exact Solution
phi_exact = phi0 + (phiL - phi0) .* (exp(rho_u*x/Gamma) - 1) ./ (exp(rho_u*L/Gamma) - 1);

%% Output Table

fprintf('\nNode   x        Exact      CD      %%E(CD)   Upwind     %%E(Up)\n');
fprintf('---------------------------------------------------------------------\n');

for i = 1:N
    err_cd = (phi_exact(i) - phi_cd(i))*100/phi_exact(i);
    err_up = (phi_exact(i) - phi_up(i))*100/phi_exact(i);

    fprintf('%3d   %5.2f   %8.5f   %6.4f   %6.2f    %6.4f    %6.2f\n', ...
        i, x(i), phi_exact(i), phi_cd(i), err_cd, phi_up(i), err_up);
end
%% Plot

figure
plot(x, phi_exact, 'k-', 'LineWidth', 2); 
hold on
plot(x, phi_cd, 'ro--', 'LineWidth', 1.5)
plot(x, phi_up, 'bs-.', 'LineWidth', 1.5)
hold off
xlabel('x')
ylabel('\phi')
title(['1D Advection–Diffusion (Pe = ', num2str(Pe), ')'])
legend('Exact', 'Central Differencing', 'Upwind')
grid on