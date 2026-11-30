function test_steve_validation_reference()
% Basic validation for the provided cycle-3 reference excerpt.
folder=fileparts(mfilename('fullpath'));
p=fullfile(folder,'STEVE_cycle3_full_reference_1min.csv');
assert(isfile(p),'Missing bundled reference CSV');
T=readtable(p);
assert(height(T)==161,'Expected 161 one-minute reference samples');
assert(all(T.time_min(:)==(0:160)'), ...
    'Reference timeline must run from minute 0 through 160');
assert(all(isfinite(T{:,{'TC2_C','TC3_C','TC4_C'}}),'all'), ...
    'Missing measured thermocouple values');
assert(median(T.vacuum_pump_command(T.time_min>=90 & T.time_min<=150))>.5, ...
    'Expected desorption vacuum pump command on');
assert(abs(median(T.P_downstream_abs_kPa(T.time_min>=90 & T.time_min<=150))-83.5)<2, ...
    'Recorded downstream pressure unexpected; check CSV version');
fprintf('STEVE cycle 3 full-cycle reference checks PASSED.\n');
end
