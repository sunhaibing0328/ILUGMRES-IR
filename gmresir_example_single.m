% GMRESIR_EXAMPLE_SINGLE
% Example script for comparing LU-GMRES-IR and ILU-GMRES-IR (with 3 precisions combination: single-double-quad)
% Note: Requires Advanpix multiprecision toolbox
clear all;close all;clc;
fprintf('Running ILU-GMRES-IR: single-double-quad \n');
%%  ----single---preconditioning----
pre_flag_vec = [0,1,4,5,6,9];
% pre_flag_vec = 1;
% 0: using ilu(0) for preconditioning;
% 1: using lu for preconditioning;
% 4:using ilu(10^(-4)) for preconditioning;
% 5:using ilu(10^(-5)) for preconditioning;
% 6:using ilu(10^(-6)) for preconditioning;
% 9: no preconditioning method used.
for i_pre_flag = 1:length(pre_flag_vec)
    pre_flag = pre_flag_vec(i_pre_flag);
    % results optput
    switch pre_flag
        case {0,4,5,6}
            excel_filename = ['Results_single_ilu',num2str(pre_flag),'.xlsx'];
        case 1
            excel_filename = 'Results_single_lu.xlsx';
        case 9
            excel_filename = 'Results_single_nopre.xlsx';
    end
    sheetname = 'Performance_Data';
    % check if the file exists
    if ~exist(excel_filename, 'file')
        headers = {'MatrixName', 'size(A)','NNZ(A)','k(A)','k(tilde(A))','NNZ(L)+NNZ(U)','Iteration', 'TimePrecond', 'TimeIter', 'TimeTotal'};
        writecell(headers, excel_filename, 'Sheet', sheetname, 'Range', 'A1');
    end
    %%
    for i = 1:length(matFiles)
        current_matrix= matFiles(i).name; 
        load(current_matrix); 
        [~, matrix_name, ~] = fileparts(current_matrix);
        A = Problem.A;
        maxit = 10;
        rng(1); 
        n = length(A);
        b = randn(n,1);   
        fprintf('-------------------------single : solving matrix %s!!-------------------------------\n',matrix_name)   
        [flag,x,NNZA,kinfA,kinfAt,NNZ_LU,gmresits,precond_time,iter_time]  = gmresir3(A,b,1,2,4,maxit,1e-8,pre_flag,matrix_name);
        drawnow
        iter = [num2str(sum(gmresits)),'('];
        for index = 1:length(gmresits)
            if index==1
                iter = [iter,num2str(gmresits(1))];
            else
                iter = [iter,',',num2str(gmresits(index))];
            end
        end
        iter = [iter,')'];
        time_total = precond_time+iter_time;
        kinfA = sprintf('%.2e', kinfA);
        kinfAt = sprintf('%.2e', kinfAt);
        row_data = {current_matrix, n,NNZA,kinfA,kinfAt,NNZ_LU,iter, precond_time, iter_time, time_total};
        writecell(row_data, excel_filename, 'Sheet', sheetname, 'WriteMode', 'append');
        fprintf('----------------------single : matrix %s solving finished!!-------------------------------\n',matrix_name)
    end
end
