%% =========================================================
% Complete all experiments in datos.Exp using:
%   evol_new = make_complete_evol_from_evol(evol)
%
% INPUT:
%   datos.Exp   -> array or cell array of incomplete evol structs
%
% OUTPUT:
%   datosExp_complete
%
% Optional:
%   save('datosExp_complete.mat','datosExp_complete')
%% =========================================================
load Data_pFdeR.mat

if iscell(datos.Exp)
    
    nExp = numel(datos.Exp);
    datosExp_complete = cell(size(datos.Exp));
    
    for k = 1:nExp
        fprintf('Completing experiment %d / %d...\n', k, nExp);
        datosExp_complete{k} = make_complete_evol_from_evol(datos.Exp{k});
    end
    
else
    
    nExp = numel(datos.Exp);
    datosExp_complete = repmat(datos.Exp(1), size(datos.Exp));
    
    for k = 1:nExp
        fprintf('Completing experiment %d / %d...\n', k, nExp);
        datosExp_complete(k) = make_complete_evol_from_evol(datos.Exp(k));
    end
    
end

fprintf('Done. %d experiments completed.\n', nExp);

% Optional save
% save('datosExp_complete.mat', 'datosExp_complete');