function out = BMP_Case3
out{1} = @init;
out{2} = @fun_eval;
out{3} = [];
out{4} = [];
out{5} = [];
out{6} = [];
out{7} = [];
out{8} = [];
out{9} = [];

% --------------------------------------------------------------------------
function dydt = fun_eval(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
dydt=[par_Lambda*kmrgd(4)^par_nu/(par_Kh^par_nu+kmrgd(4)^par_nu)-par_k4*par_B*kmrgd(1)+par_km4*kmrgd(2)-par_k7*kmrgd(4)*kmrgd(1)+par_km7*kmrgd(3)-par_deltaD*kmrgd(1);
par_k4*par_B*kmrgd(1)-par_km4*kmrgd(2)-par_k6*kmrgd(2)*(par_Rtot-kmrgd(4)-kmrgd(3))+par_km6*kmrgd(3)-par_deltaD*kmrgd(2);
par_k6*kmrgd(2)*(par_Rtot-kmrgd(4)-kmrgd(3))+par_k7*kmrgd(4)*kmrgd(1)-(par_km6+par_km7+par_deltaD)*kmrgd(3);
par_k5*par_B*(par_Rtot-kmrgd(4)-kmrgd(3))-par_km5*kmrgd(4)+(par_km7+par_deltaD)*kmrgd(3)-par_k7*kmrgd(4)*kmrgd(1);];

% --------------------------------------------------------------------------
function [tspan,y0,options] = init
handles = feval(BMP_Case3);
y0=[0,0,0,0];
options = odeset('Jacobian',[],'JacobianP',[],'Hessians',[],'HessiansP',[]);
tspan = [0 10];

% --------------------------------------------------------------------------
function jac = jacobian(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
% --------------------------------------------------------------------------
function jacp = jacobianp(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
% --------------------------------------------------------------------------
function hess = hessians(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
% --------------------------------------------------------------------------
function hessp = hessiansp(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
%---------------------------------------------------------------------------
function tens3  = der3(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
%---------------------------------------------------------------------------
function tens4  = der4(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
%---------------------------------------------------------------------------
function tens5  = der5(t,kmrgd,par_B,par_k4,par_km4,par_k5,par_km5,par_k6,par_km6,par_k7,par_km7,par_deltaD,par_deltaE,par_Lambda,par_nu,par_Kh,par_Rtot)
