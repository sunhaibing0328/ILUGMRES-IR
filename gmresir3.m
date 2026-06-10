function [flag,x,NNZA,kinfA,kinfAt,NNZ_LU,gmresits,precond_time,iter_time] = gmresir3(A,b,precf,precw,precr,iter_max,gtol,pre_flag,matrix_name)
%GMRESIR3  GMRES-based iterative refinement in three precisions.
%     [flag,x,NNZA,kinfA,kinfAt,NNZ_LU,gmresits,precond_time,iter_time] = gmresir3(A,b,precf,precw,precr,iter_max,gtol,pre_flag,matrix_name)
%     solves Ax = b using gmres-based iterative refinement with at most iter_max ref. steps and GMRES convergence  tolerance gtol, with
%     LU factors computed in precision precf:
%       * half if precf = 0,
%       * single if precf = 1,
%       * double if precf = 2,
%     working precision precw:
%       * single if precw = 1,
%       * double if precw = 2,
%     and residuals computed at precision precr:
%       * single if precr = 1,
%       * double if precr = 2,
%       * quad if precr = 4
%
%   Note: Requires Cleve Laboratory and Advanpix multiprecision toolbox, and
% chop library (https://github.com/higham/chop)

if precf ~=0 && precf ~=1 && precf ~= 2, error('precf should be 0, 1 or 2'), end
if precw ~=0 && precw ~=1 && precw ~= 2, error('precw should be 0, 1 or 2'), end
if precr ~=1 && precr ~= 2 && precr ~= 4, error('precr should be 1, 2, or 4'), end

n = length(A);flag = 1; iter_time=0;NNZA = nnz(A);

if precf == 1
    fprintf('**** Factorization precision is single.\n')
    ufs = 'single';
elseif precf == 2
    fprintf('**** Factorization precision is double.\n')
    ufs = 'double';
else
    fprintf('**** Factorization precision is half.\n')
    ufs = 'half';
    fp.format = 'h';
    chop([],fp);
end
%%
if precw == 2
    fprintf('**** Working precision is double.\n')
    uws = 'double';
    A = double(A);
    b = double(b);
    u = eps('double');
else
    fprintf('**** Working precision is single.\n')
    uws = 'single';
    A = single(A);
    b = single(b);
    u = eps('single');
end

if precr == 1
    fprintf('**** Residual precision is single.\n')
    urs = 'single';
elseif precr == 2
    fprintf('**** Residual precision is double.\n')
    urs = 'double';
else
    fprintf('**** Residual precision is quad.\n')
    urs = 'quad';
    mp.Digits(34);
end

xact = double(mp(double(A),34)\mp(double(b),34)); 

[L,LL,U,P,precond_time] = Precd(A,pre_flag,precf,ufs);
A = full(A); L = full(L);LL = full(LL);U = full(U);P = full(P);
if precf == 1
    t_ini_x0_start = tic;
    x =  U\(L\(P*single(b)) );
    t_ini_x0_end = toc(t_ini_x0_start);
elseif precf == 2
    t_ini_x0_start = tic;
    x =  U\(L\(P*double(b)));
    t_ini_x0_end = toc(t_ini_x0_start);
else
    t_ini_x0_start = tic;
    x =  U\(LL\(P*chop(b)) );
    t_ini_x0_end = toc(t_ini_x0_start);
end
NNZ_LU = nnz(L)+nnz(U);
%%
%Compute condition number of A, of preconditioned system At, cond(A), and
%cond(A,x) for the exact solution
At = double(mp(double(U),34)\(mp(double(L),34)\( mp(double(P),34)*mp(double(A),34)))); % preconditioned matrix
kinfA = cond(mp(double(A),34),'inf'); %\kappa_\infty(A)
kinfAt = cond(mp(double(At),34),'inf');%\kappa_\infty(U\(L\A))
condAx = norm(abs(inv(mp(double(A),34)))*abs(mp(double(A),34))*abs(xact),inf)/norm(xact,inf);
condA = norm(abs(inv(mp(double(A),34)))*abs(mp(double(A),34)),'inf'); %cond_\infty(A)

%%
t_x0_start = tic;
%Note: when kinf(A) is large, the initial solution x can have 'Inf's in it
%If so, default to using 0 as initial solution
if sum(isinf(single(x)))>0 || sum(isnan(single(x)))>0
    x =  zeros(size(b,1),1);
    fprintf('**** Warning: x0 contains Inf. Using 0 vector as initial solution.\n')
end

%Store initial solution in working precision
if precw == 0
    x = chop(x);
elseif precw == 2
    x = double(x);
else
    x = single(x);
end
t_x0_end = toc(t_x0_start); %initial time
%%
cged = false;
iter = 0; dx = 0; rd = 0;

%Array to store total number of gmres iterations in each ref step
gmresits = [];

%Array to store final relative (preconditioned) residual norm in gmres
gmreserr = [];

while ~cged
    %%
    t_iter_solve_start = tic;
    %Compute size of errors, quantities in bounds
    ferr(iter+1) = double(norm(mp(double(x),34)-mp(xact,34),'inf')/norm(mp(xact,34),'inf'));
    mu(iter+1) = norm(double(A)*(mp(double(x),34)-mp(xact,34)),'inf')/(norm(mp(double(A),34),'inf')*norm(mp(double(x),34)-mp(xact,34),'inf')); 
    res = double(b) - double(A)*double(x);
    nbe(iter+1) = double(norm(mp(res,34),'inf')/(norm(mp(double(A),34),'inf')*norm(mp(double(x),34),'inf')+ norm(mp(double(b),34),'inf')));
    temp = double( abs(mp(res,34)) ./ (abs(mp(double(A),34))*abs(mp(double(x),34)) + abs(mp(double(b),34))) );
    temp(isnan(temp)) = 0; % Set 0/0 to 0.
    cbe(iter+1) = max(temp);
    iter = iter + 1;
    if iter > iter_max
        iter_time = iter_time+t_ini_x0_end+t_x0_end;
        break;
    end

    %Check convergence--only ferr and nbe is considered for large and
    %ill-conditioned matrix
    % if max([ferr(iter) nbe(iter) ]) <= u
    %     flag = 0;
    %     iter_time = iter_time+t_ini_x0_end+t_x0_end;
    %     break;
    % end
    %Check convergence
    if max([ferr(iter) nbe(iter) cbe(iter)]) <= u
        flag = 0;
        iter_time = iter_time+t_ini_x0_end+t_x0_end;
        break;
    end
    
    %Compute residual vector
    if precr == 1
        rd = single(b) - single(A)*single(x);
    elseif precr == 2
        rd = double(b) - double(A)*double(x);
    else
        rd = mp(double(b),34) - mp(double(A),34)*mp(double(x),34);
    end
    
    %Scale residual vector
    norm_rd = norm(rd,inf);
    rd1 = rd/norm_rd;
    
    %Call GMRES to solve for correction term
    if precw == 2
        [d, err, its, ~] = gmres_dq( A, zeros(n,1), double(rd1), LL, U, n, 1, gtol);
    else
        [d, err, its, ~] = gmres_sd( A, single(zeros(n,1)), single(rd1), LL, U, n, 1, gtol);
    end
    t_iter_solve_end = toc(t_iter_solve_start);
    %%
    % Compute quantities in bounds for plotting
    lim(iter) = double( 2*u*cond(mp(double(A),34),'inf')*mu(iter));
    lim2(iter) = double(2*u*condA);  
    dact = mp(double(A),34)\mp(double(rd1),34);
    etai(iter) = norm(double(mp(double(d),34)-dact),'inf')/norm(dact,'inf');   
    phi(iter) = min(lim(iter),lim2(iter))+etai(iter);
    
    %Record number of iterations gmres took
    gmresits = [gmresits,its];
    disp(sprintf('the iterations of GMRES for each step:%d\n',its));
    %Record final relative (preconditioned) residual norm in GMRES
    gmreserr = [gmreserr,err(end)];
    
    %Record relative (preconditioned) residual norm in each iteration of
    %GMRES (so we can look at convergence trajectories if need be)
    gmreserrvec{iter} = err;
    %%
    t_iter_x_start = tic;
    xold = x;
    
    %Update solution
    if precw == 0
        x = x + chop(norm_rd)*chop(d);
    elseif precw == 2
        x = x + norm_rd*double(d);
    else
        x = x + single(norm_rd)*single(d);
    end
    dx = norm(x-xold,'inf')/norm(x,'inf');
    
    %Check if dx contains infs, nans, or is 0
    if dx == Inf || isnan(double(dx))
        plt = 0;
        break;
    end
    t_iter_x_end = toc(t_iter_x_start);
    iter_time = iter_time+t_iter_solve_end+t_iter_x_end;
    %%
end


Generate plots

%Create ferr, nbe, cbe plot
fig1 = figure();
semilogy(0:iter-1, ferr, '-rx');
hold on
semilogy(0:iter-1, nbe, '-bo');
hold on
semilogy(0:iter-1, cbe, '-gv');
hold on
semilogy(0:iter-1, double(u)*ones(iter,1), '--k');

%Ensure only integers labeled on x axis
atm = get(gca,'xticklabels');
m = str2double(atm);
xlab = [];
num = 1;
for i = 1:numel(m)
    if ceil(m(i)) == m(i)
        xlab(num) = m(i);
        num = num + 1;
    end
end
set(gca,'xticklabels',xlab);
set(gca,'xtick',xlab);
xlabel({'refinement step'},'Interpreter','latex');
%%
set(gca,'FontSize',35)
a = get(gca,'Children');
set(a,'LineWidth',2);
set(a,'MarkerSize',20);
%%
str_e = sprintf('%0.1e',kinfA);
tt = strcat('GMRES-IR, $\, \kappa_{\infty}(A) = ',str_e,'\,$'); 
title(tt,'Interpreter','latex');

h = legend('ferr','nbe','cbe');
set(h,'Interpreter','latex');
namehsd_err = ['_hsd_',num2str(pre_flag),'_err'];
namesdq_err = ['_sdq_',num2str(pre_flag),'_err'];
if precf==0
    fig_name = strcat( matrix_name,namehsd_err, '.fig');
    eps_name = strcat(matrix_name,namehsd_err, '.eps');
else
    fig_name = strcat( matrix_name,namesdq_err, '.fig');
    eps_name = strcat(matrix_name,namesdq_err, '.eps');
end
savefig(gcf, fig_name); 
exportgraphics(gcf, eps_name, 'ContentType', 'vector', 'BackgroundColor', 'none');

fig2 = figure();
semilogy(0:iter-2, lim, '-cx');
hold on
semilogy(0:iter-2, lim2, '-+','Color',[1 0.600000023841858 0.200000002980232]);
hold on
semilogy(0:iter-2, etai, '-mo');
hold on
semilogy(0:iter-2, phi, '-kv');
hold on
semilogy(0:iter-1, ones(iter,1), '--k');

%Use same x labels as error plot
set(gca,'xticklabels',xlab);
set(gca,'xtick',xlab);
xlabel({'refinement step'},'Interpreter','latex');
%%
set(gca,'FontSize',35)
a = get(gca,'Children');
set(a,'LineWidth',2);
set(a,'MarkerSize',20);
%%
title(tt,'Interpreter','latex');

h = legend('$2u_s \kappa_{\infty}(A)\mu_i$','$2u_s$cond$(A)$', '$u_s \Vert E_i \Vert_\infty$','$\phi_i$');
h.Units = 'normalized';
pos = h.Position;

pos(3) = pos(3) * 0.55;
pos(1) = pos(1)+0.15;
h.Position = pos;
set(h,'Interpreter','latex');
namehsd_coe = ['_hsd_',num2str(pre_flag),'_coe'];
namesdq_coe = ['_sdq_',num2str(pre_flag),'_coe'];
if precf==0
    fig_name = strcat( matrix_name,namehsd_coe, '.fig');
    eps_name = strcat(matrix_name,namehsd_coe, '.eps');
else
    fig_name = strcat( matrix_name,namesdq_coe, '.fig');
    eps_name = strcat(matrix_name,namesdq_coe, '.eps');
end
savefig(gcf, fig_name); 
exportgraphics(gcf, eps_name, 'ContentType', 'vector', 'BackgroundColor', 'none');

end
