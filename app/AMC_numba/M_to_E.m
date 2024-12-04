clc
clear all

format long g
% format shortG
% Md = 325.0288;
% M = Md*(pi/180);
% e = 0.0006703;
% Omega = 247.4627;
% omega = 130.5360;
% inclination = 51.6416;

Md = 151.9585;
M = Md*(pi/180);
e = 0.0164132;
Omega = 262.5108;
omega = 299.4144;
inclination = 26.2167;

E(1) = M

for i = 2:10000
    E(i) = M + e*sin(E(i-1));

    if (abs( (E(i) - E(i-1))/E(i) ) < 1e-9)
        break
    end
end

EE = E(end);

% % (cos(EE) - e)/(1 - e*cos(EE))

% TA = acosd( (cos(EE) - e)/(1 - e*cos(EE)) 
% 
TA = atan2d( (sin(EE)*(sqrt(1-e.^2))), (cos(EE) - e) );

TA = 360 + TA;


fd1 = M + (2*e - 0.25*e.^3).*sin(M) + (1.25*e.^2).*(sin(2*M)) + (13/12)*(e.^3)*sin(3*M);

fd_new = M + 2*e*sin(M) + (5/4)*(e.^2)*sin(2*M) + ((e.^3)/12)*(13*sin(3*M) - 3*sin(M)) + ((e.^3)/12)*(103*sin(4*M) - 44*sin(2*M)) + ...
    ((e.^5)/960)*(1097*sin(5*M) - 645*sin(3*M) + 50*sin(M)) + ((e.^6)/960)*(1223*sin(6*M) - 902*sin(4*M) + 85*sin(2*M));

% fdold = vpa(fd1);
fdold = fd1;
% fd = vpa(fd_new);
fd = fd_new;

f = fd*(180/pi);

% n_rev_day = 15.72125391563537;
n_rev_day = 16.20074054;

nd = n_rev_day*(1/86400)*2*(pi);

T = 2*pi*nd;
mu = 3.986004418e14;

% a = ( ((T.^2)*mu) / (4*pi*pi) ).^(1/3)


a = ( mu / (nd.^2) ).^(1/3)

a_km = a/1000;

p = a*(1 - e.^2);

radius = p/(1 + e*cos(fd));
% radiussdsd = p/(1 + e*cos(f))
radius_km = radius/1000

Theta = f + omega;

cO = cosd(Omega);
cT = cosd(Theta);
cI = cosd(inclination);
cw = cosd(omega);

sO = sind(Omega);
sT = sind(Theta);
sI = sind(inclination);
sw = sind(omega);

% r_ijk =  [radius*(cO*cT - sO*sT*cI) radius*(sO*cT + cO*sT*cI) radius*sT*sI]/1000
% norm(r_ijk)
% 
% h = sqrt(p*mu);
% 
% mu_d_h = mu/h;
% vx = mu_d_h*(cO*(sT + e*sw) + sO*(cT + e*cw)*cI);
% vy = mu_d_h*(sO*(sT + e*sw) - cO*(cT + e*cw)*cI);
% vz = mu_d_h*(cT + e*cw)*sI;
% 
% 
% v_ijk = [vx vy vz];
% 
% v_ijk_km = v_ijk/1000



%------------
R_OI = [  cw*cO - sw*cI*sO,   cw*sO + sw*cI*cO, sw*sI;
       -(sw*cO + cw*cI*sO), (cw*cI*cO - sw*sO), cw*sI;
                     sI*sO,             -sI*cO,    cI];


r_O = [radius*cosd(f), radius*sind(f), 0];

r_I = R_OI'*r_O';

h = sqrt(p*mu);
v_O = (h/p)*[-sind(f), (e + cosd(f)), 0];
v_I = R_OI'*v_O'/1000


(r_I)/1000