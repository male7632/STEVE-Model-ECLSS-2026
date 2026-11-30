function test_steve_late_breakthrough()
% Synthetic regression tests for false early-time breakthrough flags.
t=(0:0.5:80)'; inlet=0.29141;
% Early release starts ABOVE 5% and decays. True late 5% crossing ~72 min.
y=0.005+0.20*exp(-t/4)+0.00060*max(0,t-55);
[t5,details]=steve_late_breakthrough(t,y,inlet,0.05);
assert(isfinite(t5) && t5>65 && t5<77,...
    'Late 5%% crossing must follow the initial release transient.');
assert(details.trough_min>=20);
t10=steve_late_breakthrough(t,y,inlet,0.10);
assert(isnan(t10),'10%% threshold should be unreached by 80 min.');
yFault=0.005+0.20*exp(-t/4)+0.00005*max(0,t-55);
t5Fault=steve_late_breakthrough(t,yFault,inlet,0.05);
assert(isnan(t5Fault),'Fault case should have no late 5%% crossing.');
% A deliberately constructed upward crossing should interpolate correctly.
t2=(0:10:80)'; y2=0.10*exp(-t2/2)+0.0008*max(0,t2-40);
tC=steve_late_breakthrough(t2,y2,0.3,0.05);
assert(tC>50 && tC<70,'Interpolated late crossing out of expected range.');
fprintf('STEVE late-breakthrough detection checks PASSED.\n');
end
