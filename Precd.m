function [L,LL,U,P,precond_time] = Precd(A,pre_flag,precf,ufs)
[uh,xmins,xmin,xmax] = float_params(ufs);
%% factorization
    if pre_flag==1 % Compute LU factorization
        disp('perform LU Precondition')
        if precf == 1
            pre_start = tic;
            A_single = single(A);
            [L,U,P] = lu(A_single);
            LL = single(double(P')*double(L));
            precond_time = toc(pre_start);
    
        elseif precf == 2
            pre_start = tic;
            A_double = double(A);
            [L,U,P] = lu(A_double);
            LL = double(P')*double(L);
            precond_time = toc(pre_start);
    
        else
            pre_start = tic;
            A_half = chop(A);
            [L,U,P] = lu(A_half);
            LL = double(P')*double(L);
            LL = chop(LL); U = chop(U);
            precond_time = toc(pre_start);
    
            if ( sum(sum(isinf(single(LL))))>0 || sum(sum(isnan(single(LL))))>0 || sum(sum(isinf(single(U))))>0 || sum(sum(isnan(single(U))))>0 )
                fprintf('**************%s need to scale------------',matrix_name)
                [Ah,R,C] = scale_diag_2side(A);
                mu = (0.1)*xmax;
                Ah = mu*Ah;
                pre_start = tic;
                Ah_half =  chop(Ah) ;
                [L,U,P] = lu(Ah_half);
                LL = double(P')*double(L);
                LL = (1/mu)*sparse(diag(1./diag(R)))*(double(LL));
                U = (U)*sparse(diag(1./diag(C)));
                LL = chop(LL);U = chop(U);
                precond_time = toc(pre_start);
            end
    
        end
    elseif pre_flag==0 % Compute ILU0 factorization----sparse
        disp('perform ILU(0) Precondition') 
         if precf == 1
            pre_start = tic;
            A_single = single(A);
            [L,U] = ilu(A_single);
            precond_time = toc(pre_start);
            LL = L;P = speye(size(A), 'single');
    
        elseif precf == 2
            pre_start = tic;
            A_double = double(A);
            [L,U] = ilu(A_double);
            precond_time = toc(pre_start);
            LL = L;P = speye(size(A));
    
        else
            pre_start = tic;
            A_half = chop(A);
            [L,U] = ilu(A_half);
            L = chop(L); U = chop(U);
            precond_time = toc(pre_start);
            LL = L; P = chop(speye(size(A)));
    
            if ( sum(sum(isinf(single(LL))))>0 || sum(sum(isnan(single(LL))))>0 || sum(sum(isinf(single(U))))>0 || sum(sum(isnan(single(U))))>0 )
                fprintf('**************%s need to scale------------',matrix_name)
                [Ah,R,C] = scale_diag_2side(A);
                mu = (0.1)*xmax;
                Ah = sparse(mu*Ah);
                pre_start = tic;
                Ah_half =  chop(Ah) ;
                [L,U] = ilu(Ah_half);
                LL = (1/mu)*sparse(diag(1./diag(R)))*(double(L));
                U = (U)*sparse(diag(1./diag(C)));
                LL = chop(LL);U = chop(U);
                precond_time = toc(pre_start);
            end
         end
    
    elseif pre_flag==4||pre_flag==5||pre_flag==6 % Compute ILU factorization
        disp('perform ILU  Precondition')
        opt.type='crout';
        if pre_flag == 4
            opt.droptol = 1e-4;
            fprintf('the droptol of ILU is:%.0e\n',opt.droptol);
        elseif pre_flag == 5
            opt.droptol = 1e-5; 
            fprintf('the droptol of ILU is:%.0e\n',opt.droptol);
        else
            opt.droptol = 1e-6;
            fprintf('the droptol of ILU is:%.0e\n',opt.droptol);
        end
        if precf == 1
            pre_start = tic;
            A_single = single(A);
            [L,U] = ilu(A_single,opt);
            precond_time = toc(pre_start);
            LL = L;P = speye(size(A), 'single');
    
        elseif precf == 2
            pre_start = tic;
            A_double = double(A);
            [L,U] = ilu(A_double,opt);
            precond_time = toc(pre_start);
            LL = L;P = speye(size(A));
  
        else
            pre_start = tic;
            A_half = chop(A);
            [L,U] = ilu(A_half,opt);
            L = chop(L); U = chop(U);
            precond_time = toc(pre_start);
            LL = L; P = chop(speye(size(A)));
    
            if ( sum(sum(isinf(single(LL))))>0 || sum(sum(isnan(single(LL))))>0 || sum(sum(isinf(single(U))))>0 || sum(sum(isnan(single(U))))>0 )
                fprintf('**************%s need to scale------------',matrix_name)
                [Ah,R,C] = scale_diag_2side(A);
                mu = (0.1)*xmax;
                Ah = sparse(mu*Ah);
                pre_start = tic;
                Ah_half =  chop(Ah,opt) ;
                [L,U] = ilu(Ah_half);
                LL = (1/mu)*sparse(diag(1./diag(R)))*(double(L));
                U = (U)*sparse(diag(1./diag(C)));
                LL = chop(LL);U = chop(U);
                precond_time = toc(pre_start);
    
            end
         end
    
    else % No preconditioning
        precond_time = 0;
        disp('No Precondition') 
        if precf == 1
            L = speye(size(A), 'single'); LL = L;U = LL;P = LL;
        elseif precf==2
            L = speye(size(A));LL = L;U = LL;P = LL;
        else
            L = chop(speye(size(A)));LL = L;U = LL;P = LL;
        end
    end
end