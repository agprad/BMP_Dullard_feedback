function profiles = measured_dpp_sog_profiles(n)
% Interpolate peak-normalized expression at cell centers from VM to DM.
dataDir = fullfile(fileparts(mfilename('fullpath')),'data');
x = ((1:n)-0.5)/n;
profiles.dpp = relativeProfile(fullfile(dataDir,'dppavg.mat'),x);
profiles.sog = relativeProfile(fullfile(dataDir,'sogprofile_wt.mat'),x);
end

function shape = relativeProfile(file,x)
% In both files s is the position grid and t is the relative signal.
profile = load(file,'s','t');
peak = max(profile.t);
assert(all(isfinite(profile.t) & profile.t >= 0) && peak > 0, ...
    'Expected nonnegative signal with a positive peak in %s.',file);
shape = interp1(profile.s,profile.t/peak,x,'pchip');
end
