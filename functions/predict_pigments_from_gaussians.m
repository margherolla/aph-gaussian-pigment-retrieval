function [pigTbl, modelInfo] = predict_pigments_from_gaussians(G, model_file, tchla_file)
% Apply the calibrated Shape-Magnitude Hybrid pigment retrieval model.
% G: table of Gaussian amplitudes (m^-1). Outputs: pigments (mg m^-3).
% Hex and But regimes use retrieved TChla for absorption-only application.
% Invalid predictors yield NaN; no recalibration or clustering is performed.
if nargin < 2 || isempty(model_file)
    root = fileparts(fileparts(mfilename('fullpath')));
    model_file = fullfile(root,'models','FINAL_MLR_coefficients.csv');
end
if nargin < 3 || isempty(tchla_file)
    tchla_file = fullfile(fileparts(model_file),'FINAL_TChla_agaus676_model.csv');
end
requiredG = {'agaus_434_newpeaks','agaus_496_newpeaks', ...
    'agaus_524_newpeaks','agaus_676_newpeaks'};
assert(all(ismember(requiredG,G.Properties.VariableNames)), ...
    'Missing required Gaussian amplitude columns.');
A = G{:,requiredG};
n = height(G);
S = sum(A,2);
validX = all(isfinite(A) & A > 0,2) & isfinite(S) & S > 0;
X = nan(n,4);
X(validX,:) = [log10(S(validX)), A(validX,1:3)./S(validX)];
validX = validX & all(isfinite(X),2);
D = [ones(n,1),X];
C = readtable(model_file,'TextType','string');
T = readtable(tchla_file,'TextType','string');
assert(height(T)==1 && T.Target=="TChla" && ...
    T.Predictor=="agaus_676_newpeaks" && ...
    all(isfinite([T.Intercept,T.Slope])), 'Invalid TChla coefficient file.');
TChla = nan(n,1);
m = isfinite(A(:,4)) & A(:,4)>0;
TChla(m) = 10.^(T.Intercept + T.Slope.*log10(A(m,4)));
pigTbl = table(TChla);
threshold = 0.387509;
validT = isfinite(TChla) & TChla > 0;
low = validX & validT & TChla <= threshold;
high = validX & validT & TChla > threshold;
pigments = {'Chlc3','Chlc2','Peri','But','Fuco','Hex','Pras', ...
    'Neo','Viola','Lut','Allo','Zea','TChlb'};
coefNames = {'Intercept','Beta_log10S','Beta_f434','Beta_f496','Beta_f524'};
for k = 1:numel(pigments)
    p = pigments{k};
    y = nan(n,1);
    if ismember(p,{'Hex','But'})
        y(low) = 10.^(D(low,:)*getCoefficients(C,p,'LOW',coefNames));
        y(high) = 10.^(D(high,:)*getCoefficients(C,p,'HIGH',coefNames));
    else
        y(validX) = 10.^(D(validX,:)*getCoefficients(C,p,'GLOBAL',coefNames));
    end
    pigTbl.(p) = y;
end
modelInfo = struct();
modelInfo.model_file = model_file;
modelInfo.tchla_file = tchla_file;
modelInfo.predictors = {'log10_S','f434','f496','f524'};
modelInfo.TChla_threshold_for_HexBut = threshold;
modelInfo.formula = 'log10(y) = intercept + b1*log10(S) + b2*f434 + b3*f496 + b4*f524';
modelInfo.n_valid_predictor_rows = nnz(validX);
modelInfo.regime_source = 'Retrieved TChla';
end

function b = getCoefficients(C,p,regime,coefNames)
idx = C.Pigment == string(p) & C.Regime == string(regime);
assert(nnz(idx)==1,'Expected one coefficient row for %s / %s.',p,regime);
b = C{idx,coefNames}.';
assert(all(isfinite(b)),'Nonfinite coefficients for %s / %s.',p,regime);
end
