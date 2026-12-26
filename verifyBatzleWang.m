function verifyBatzleWang()
% VERIFYBATZLEWANG Check the corrected functions against frozen reference values.
% From the extracted package or repository root, run verifyBatzleWang.
% Requires MATLAB with output argument validation. No additional toolbox.
root = fileparts(mfilename('fullpath'));
oldPath = path;
cleanupPath = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root, 'Gas'), fullfile(root, 'Oil'), '-begin');
assert(strcmpi(which('gasBatzleWang'), fullfile(root,'Gas','gasBatzleWang.m')), ...
    'Another gasBatzleWang.m shadows the copy to test.');
assert(strcmpi(which('deadOilBatzleWang'), fullfile(root,'Oil','deadOilBatzleWang.m')), ...
    'Another deadOilBatzleWang.m shadows the copy to test.');

gas = readtable(fullfile(root,'checks','gas_reference.csv'));
oil = readtable(fullfile(root,'checks','oil_reference.csv'));
assert(height(gas)==454 && height(oil)==6, 'Unexpected reference data.');
[rho, v, k] = gasBatzleWang(gas.T_C, gas.P_MPa, gas.G);
checkResults([rho v k], [gas.rho_kg_m3 gas.V_ms gas.K_GPa], 'gas');
[rho, v, k] = deadOilBatzleWang(oil.T_C, oil.P_MPa, oil.API);
checkResults([rho v k], [oil.rho_kg_m3 oil.V_ms oil.K_GPa], 'oil');

% Repeat both published function examples with row vectors.
[rho, v, k] = gasBatzleWang([50 80], [20 40], [0.65 0.8]);
checkResults([rho(:) v(:) k(:)],gas{453:454,4:6},'gas example');
[rho, v, k] = deadOilBatzleWang([60 70], [25 30], [35 35]);
checkResults([rho(:) v(:) k(:)],oil{3:4,4:6},'oil example');

% A single low-pressure example gave an imaginary velocity with the old code.
[rho, v, k] = gasBatzleWang(80,5,0.7);
checkResults([rho v k],gas{452,4:6},'gas at 5 MPa');

% Ensure matrix inputs keep their dimensions and values.
rows = 451:454;
[rho, v, k] = gasBatzleWang(reshape(gas.T_C(rows),2,2), ...
    reshape(gas.P_MPa(rows),2,2),reshape(gas.G(rows),2,2));
assert(isequal(size(rho),[2 2]) && isequal(size(v),[2 2]) && isequal(size(k),[2 2]));
checkResults([rho(:) v(:) k(:)],gas{rows,4:6},'matrix');
fprintf('Passed all regression checks for gas and dead oil.\n');
end

function checkResults(actual, expected, label)
assert(isequal(size(actual),size(expected)), 'Shape mismatch for %s.', label);
assert(isreal(actual) && all(isfinite(actual(:))) && all(actual(:)>0), ...
    'Non-positive, non-finite or complex output for %s.', label);
relative = abs(actual - expected)./abs(expected);
assert(max(relative(:))<1e-10, 'Mismatch for %s. Maximum relative error %.4g.', ...
    label,max(relative(:)));
end

