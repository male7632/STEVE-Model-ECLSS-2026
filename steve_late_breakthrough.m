function [tCross_min, info] = steve_late_breakthrough(time_min, outlet_volpct, inlet_volpct, fraction, minSearch_min)
% STEVE_LATE_BREAKTHROUGH  First upward CO2 threshold crossing AFTER initial release.
%
% [t5,info] = steve_late_breakthrough(t, yOut, inletCO2_volpct, 0.05);
% [t10,info] = steve_late_breakthrough(t, yOut, inletCO2_volpct, 0.10);
%
% Unlike a naive first crossing, this excludes the large early release
% transient. It locates the lowest outlet CO2 measurement from minute 20
% onwards, then searches for the first UPWARD crossing from below the
% requested fraction of the inlet concentration. Linear interpolation
% between simulated time samples estimates the crossing time.
%
% Return NaN when the late-stage threshold is not reached by the end of
% adsorption. A NaN is not a failed simulation and should not be replaced
% with 80 minutes. 'minSearch_min' is configurable (default: 20 min).
%
% Valid for this 80-minute hot-bed STEVE cycle; do not apply blindly to
% experiments lacking an initial release/clearance transient.
if nargin < 5 || isempty(minSearch_min), minSearch_min = 20; end
validateattributes(inlet_volpct,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(fraction,{'numeric'},{'scalar','real','finite','>',0,'<',1});
validateattributes(minSearch_min,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(time_min,{'numeric'},{'vector','real','finite'});
validateattributes(outlet_volpct,{'numeric'},{'vector','real'});
t = time_min(:); y = outlet_volpct(:);
assert(numel(t)==numel(y) && numel(t)>=3,'Time and outlet arrays must match.');
assert(all(diff(t)>0),'Time must be strictly increasing.');
threshold = inlet_volpct * fraction;
valid = find(t>=minSearch_min & isfinite(y));
assert(~isempty(valid),'No valid CO2 data at or after minSearch_min.');
[~,imin] = min(y(valid));
troughIdx = valid(imin);
tCross_min = NaN;
for k = (troughIdx+1):numel(t)
    if isfinite(y(k-1)) && isfinite(y(k)) && ...
            y(k-1) < threshold && y(k) >= threshold && y(k) > y(k-1)
        tCross_min = t(k-1) + (threshold-y(k-1))* ...
            (t(k)-t(k-1))/(y(k)-y(k-1));
        break;
    end
end
info = struct('threshold_volpct',threshold,'fraction_of_inlet',fraction, ...
    'trough_min',t(troughIdx),'trough_CO2_volpct',y(troughIdx),...
    'excluded_before_min',minSearch_min,'late_crossing_found',isfinite(tCross_min));
end
