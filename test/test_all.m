clear;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(root, 'src')));
addpath(genpath(fullfile(root, 'test')));

TestFiles = ["test_JD", "test_sJD_blkdiag", "test_sJD_coupled", ...
    "test_SI", "test_sSI", ...
    "test_TrMIN", "test_sTrMIN"];
failures = strings(0, 1);

for idx = 1 : length(TestFiles)
    try
        exctest(TestFiles(idx));
    catch exception
        failures(end + 1, 1) = TestFiles(idx);
        warning('RandomizedEigensolverToolbox:TestFailed', ...
            '%s failed: %s', TestFiles(idx), exception.message);
    end
end

fprintf('%d/%d test scripts passed.\n', length(TestFiles) - length(failures), length(TestFiles));
assert(isempty(failures), 'RandomizedEigensolverToolbox:TestFailed', ...
    'Failed test scripts: %s.', strjoin(failures, ', '));

function exctest(name)
    eval(name);
end
