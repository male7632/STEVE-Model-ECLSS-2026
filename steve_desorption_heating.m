function Qheater = steve_desorption_heating(Tw, p)
% STEVE_DESORPTION_HEATING  Prescribed wall heating, NOT heater hardware.
% [W/cell] uniformly distributed, smoothly reduced near an upper target.
% Unlike a prescribed T(t), the coupled thermal equation determines T.
% Trial total heating power and taper must be checked against experiment.
Tw = Tw(:);
assert(numel(Tw)==p.N,'Wall-temperature grid mismatch.');
assert(p.Qregen_total_W>=0 && p.heaterTaper_K>0,...
    'Heating power and taper must be physically valid.');
weight = min(1,max(0,(p.Tdes-Tw)/p.heaterTaper_K));
Qheater = (p.Qregen_total_W/p.N).*weight;
end
