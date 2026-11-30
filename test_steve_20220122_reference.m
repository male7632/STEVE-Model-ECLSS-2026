function test_steve_20220122_reference()
% Check source extraction and cycle comparability before scoring.
folder=fileparts(mfilename('fullpath'));
f=fullfile(folder,'STEVE_20220122_cycles2to7_1min.csv');
assert(isfile(f),'Missing compact January 22 reference: %s',f);
T=readtable(f);
assert(height(T)==966,'Expected 6 hot-bed cycles x 161 minutes');
assert(isequal(unique(T.cycle),(2:7)'), 'Expected cycles 2--7');
for cyc=(2:7)
    s=T(T.cycle==cyc,:);
    assert(height(s)==161 && all(s.time_min(:)==(0:160)'), ...
        'Incorrect timeline in cycle %d',cyc);
    assert(all(isfinite(s{:,{'TC2_C','TC3_C','TC4_C'}}),'all'), ...
        'Missing wall thermocouple measurements in cycle %d',cyc);
    assert(all(s{1,{'TC2_C','TC3_C','TC4_C'}}>180), ...
        'Cycle %d is not a hot-bed initial condition',cyc);
    assert(median(s.vacuum_pump_command(s.time_min>=90 & ...
        s.time_min<=150),'omitnan')>0.5, ...
        'Vacuum pump was not active during cycle %d desorption',cyc);
end
fprintf('STEVE independent 20220122 cycles 2--7 reference checks PASSED.\n');
end
