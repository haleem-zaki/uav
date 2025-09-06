function [x_trim, u_trim, success, resnorm, info] = solve_trim_full_s1(target, params, options)
% SOLVE_TRIM_FULL_S1 - Multi-axis trim solver using S1_FUAV dynamics
%
% USAGE:
%   [x_trim,u_trim,success,resnorm,info] = solve_trim_full_s1(target, params, options)
%
% target fields: VT (m/s), h (m), gamma (deg), phi (deg)
% params: must include params.aero and optionally params.model
% options: .solver ('lsqnonlin' or 'fsolve'), .tol, .maxiter, .verbose

if nargin < 2 || isempty(params)
    error('solve_trim_full_s1:MissingParams', 'params struct with .aero and optionally .model is required');
end
if nargin < 3, options = struct(); end
if ~isfield(options,'solver'), options.solver = 'lsqnonlin'; end
if ~isfield(options,'tol'), options.tol = 1e-8; end
if ~isfield(options,'maxiter'), options.maxiter = 200; end
if ~isfield(options,'verbose'), options.verbose = false; end

% defaults
if ~isfield(target,'VT'), target.VT = 40; end
if ~isfield(target,'h'),  target.h  = 3000; end
if ~isfield(target,'gamma'), target.gamma = 0; end
if ~isfield(target,'phi'), target.phi = 0; end

if ~isfield(params,'model') || isempty(params.model)
    M = struct(); M.mass = 540; M.S = 11.42; M.c = 1.2; M.b = 10; M.g0 = 9.80665; params.model = M;
end

% Unknowns: [alpha_deg; beta_deg; phi_deg; theta_deg; P_deg; Q_deg; R_deg; de; da; dr; thr]
z0 = [5; 0; target.phi; max(0, target.gamma + 5); 0; 0; 0; 0; 0; 0; 0.7];
lb = [-20; -20; -45; -30; -200; -200; -200; -40; -40; -40; 0];
ub = [ 40;  20;  45;  45;  200;  200;  200;  40;  40;  40; 1];

% Residual function (returns vector r)
    function r = trim_residuals(z)
        alpha = z(1); beta = z(2); phi = z(3); theta = z(4);
        Pdeg = z(5); Qdeg = z(6); Rdeg = z(7);
        de = z(8); da = z(9); dr = z(10); thr = z(11);
        VT = target.VT; h = target.h; psi = 0; Pn = 0; Pe = 0;
        x = zeros(12,1);
        x(1) = VT; x(2) = alpha; x(3) = beta; x(4) = phi; x(5) = theta; x(6) = psi;
        x(7) = Pdeg; x(8) = Qdeg; x(9) = Rdeg; x(10)=Pn; x(11)=Pe; x(12)=h;
        u = [de; da; dr; thr];
        try
            xdot = S1_FUAV(x, u, struct('alt', h), params);
        catch
            r = ones(8,1)*1e3;
            return;
        end
        % Choose residuals to zero: VT_dot, alpha_dot, beta_dot, P_dot, Q_dot, R_dot, gamma_err, phi_err
        r_dyn = xdot(1:3);      % VT_dot, alpha_dot, beta_dot
        r_ang = xdot(7:9);      % P_dot,Q_dot,R_dot
        gamma_err = (theta - alpha) - target.gamma;
        phi_err = phi - target.phi;
        r = [r_dyn; r_ang; gamma_err; phi_err]; % length 8
    end

% Select solver
use_lsq = strcmpi(options.solver, 'lsqnonlin') && exist('lsqnonlin','file');
use_fsolve = exist('fsolve','file');

info = struct(); success = false; resnorm = Inf;
if use_lsq
    opts = optimoptions('lsqnonlin','Display', ternary(options.verbose,'iter','off'), 'TolFun', options.tol, 'MaxIterations', options.maxiter);
    try
        [zopt,resnorm_vec,residual,exitflag,output] = lsqnonlin(@trim_residuals, z0, lb, ub, opts);
        info.exitflag = exitflag; info.output = output; info.residual = residual;
        success = exitflag > 0;
    catch ME
        warning('solve_trim_full_s1:lsqnonlin_failed','%s', ME.message);
        zopt = z0; resnorm = Inf; info.exitflag = -999; info.output = []; info.residual = [];
    end
elseif use_fsolve
    opts = optimoptions('fsolve','Display', ternary(options.verbose,'iter','off'), 'TolFun', options.tol, 'MaxIter', options.maxiter);
    try
        [zopt, fval, exitflag, output] = fsolve(@trim_residuals, z0, opts);
        info.exitflag = exitflag; info.output = output; info.residual = fval;
        resnorm = norm(fval);
        success = exitflag > 0;
    catch ME
        warning('solve_trim_full_s1:fsolve_failed','%s', ME.message);
        zopt = z0; resnorm = Inf; info.exitflag = -999; info.output = []; info.residual = [];
    end
else
    error('solve_trim_full_s1:NoSolver', 'lsqnonlin or fsolve required (Optimization Toolbox).');
end

% Unpack solution
alpha = zopt(1); beta = zopt(2); phi = zopt(3); theta = zopt(4);
Pdeg = zopt(5); Qdeg = zopt(6); Rdeg = zopt(7);
de = zopt(8); da = zopt(9); dr = zopt(10); thr = zopt(11);

x_trim = zeros(12,1);
x_trim(1) = target.VT; x_trim(2) = alpha; x_trim(3) = beta; x_trim(4) = phi; x_trim(5) = theta;
x_trim(6) = 0; x_trim(7) = Pdeg; x_trim(8) = Qdeg; x_trim(9) = Rdeg; x_trim(10) = 0; x_trim(11) = 0; x_trim(12) = target.h;

u_trim = [de; da; dr; thr];
resnorm = norm(trim_residuals(zopt));
success = success || (resnorm < 1e-6);
info.final_z = zopt; info.final_resnorm = resnorm;
end

% helper ternary
function out = ternary(cond,a,b)
    if cond, out = a; else out = b; end
end