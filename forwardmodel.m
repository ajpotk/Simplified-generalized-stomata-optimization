function  [Y] = forwardmodel( x )
    
% Y -- predicted values for parameters, x
try 
    
    [output_subset] = Predict_Stomata(x);
    Y = output_subset.g_w;
    
    % penalize predictions with few solutions
    F = output_subset.fraction_solve;
    dg_w_max = 999; %addition to g_w when F = 0
    d_g_w_50 = 1e-1; %addition to g_w when F = 0.5
    A = -2*log(d_g_w_50/dg_w_max);
    dg_w = dg_w_max*exp(-A*F);
    Y = Y + dg_w; 
    
catch ME
    
    % save error in other .txt file
    Error_file = 'Error_text.txt';
    
    % delete old error file, if any
    files = struct2cell(dir);
    files = files(1,:);
    is_error_file = cell2mat(cellfun(@(x) strcmp(x, Error_file), files, 'UniformOutput', 0));
    if any(is_error_file)
       delete(Error_file)
    end
    
    % create 'Output_file'
    fileID1 = fopen(Error_file, 'a'); 
    
    x = num2cell(x);
    x = cellfun(@(x) num2str(x), x, 'UniformOutput', 0);
    x(1:end - 1) = cellfun(@(x) [x, ', '], x(1:end - 1), 'UniformOutput', 0);
    x = horzcat(x{:});
    
    fprintf(fileID1, ['\r\n', ME.message]);
    fprintf(fileID1, ['\r\n x = [', x, ']']);
    
    % stop code
    error('ERROR: Error in ''Predict_Stomata''!!!')
    
end


% save results in other .txt file
Output_file = 'Output_text.txt';
files = struct2cell(dir);
files = files(1,:);
is_output_file = cell2mat(cellfun(@(x) strcmp(x, Output_file), files, 'UniformOutput', 0));

% open or create 'Output_file'
fileID2 = fopen(Output_file, 'a'); 

% Output header names
Output_names = {'alpha_hat_L', ...
                'gamma_L', ...
                'sigma_L', ...
                'K_ox_max', ...
                'a_L_0', ...
                'RWC_T_L_TLP', ...
                'RWC_S_L_TLP', ...
                'RMSE', ...
                'slope', ...
                'intercept', ...
                'fraction_solve'};

if ~any(is_output_file)
    % if creating 'Output_file' for the first time, then create header
    header_text = cellfun(@(x) [x, ', '], Output_names, 'UniformOutput', 0);
    header_text = horzcat(header_text{:});
    fprintf(fileID2, header_text);
end

N_Outputs = length(Output_names);
Outputs_new = cell(1, N_Outputs);
for i = 1:5 %small problem here, but it's fixed in processing of results, because the first 5 'Output_names' are not all 'x'
    Outputs_new{i} = x(i);
    Outputs_new{i} = [num2str(Outputs_new{i}), ', '];
end
for i = 6:N_Outputs
    Outputs_new_local = getfield(output_subset, Output_names{i});
    Outputs_new_local = num2cell(Outputs_new_local);
    Outputs_new_local = cellfun(@(x) [num2str(x), ', '], Outputs_new_local, 'UniformOutput', 0);
    Outputs_new_local = horzcat(Outputs_new_local{:});
    Outputs_new{i} = Outputs_new_local;
end
Outputs_new = horzcat(Outputs_new{:});

fprintf(fileID2, ['\r\n', Outputs_new]);

fclose(fileID2);

end



