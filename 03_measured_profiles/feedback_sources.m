function [p,dorsal] = feedback_sources(n,p)
% Shared static inputs for the Case 4 reference and Dullard simulations.
% Tsg, Tolloid and Dullard retain the original 150 um boundary from VM.
dorsal = (1:n) >= round(150*n/p.Ltot);
p.etaTsg = p.phi_T * dorsal;
p.Tld = p.tld_conc * dorsal;

% Peak BMP secretion from Dpp/Scw quasi-equilibrium (nM/min).
qB = 0;
if p.phiD + p.phiW > 0
    qB = p.V_ratio * p.phiD * p.phiW / (p.phiD + p.phiW);
end

if ~isfield(p,'useMeasuredProfiles') || p.useMeasuredProfiles
    % The screen caches peak-normalized shapes before genotype-specific scaling.
    if isfield(p,'sourceProfiles') && numel(p.sourceProfiles.dpp) == n
        profiles = p.sourceProfiles;
    else
        profiles = measured_dpp_sog_profiles(n);
    end
    p.etaB = qB * profiles.dpp;
    p.etaSog = p.phi_S * profiles.sog;
else
    sogBand = (1:n) >= round(50*n/p.Ltot) & ~dorsal;
    p.etaB = qB * dorsal;
    p.etaSog = p.phi_S * sogBand;
end
end

