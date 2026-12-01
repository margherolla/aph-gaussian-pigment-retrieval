%% Gaussian decomposition and pigment retrieval: application example
clear; clc; close all;

%% 1. User settings
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'functions'));
input_file = fullfile(root,'data','example_aph_stations.xlsx');
model_file = fullfile(root,'models','FINAL_MLR_coefficients.csv');
tchla_file = fullfile(root,'models','FINAL_TChla_agaus676_model.csv');
out_dir = fullfile(root,'outputs');
fig_dir = fullfile(root,'figures');
if ~exist(out_dir,'dir'), mkdir(out_dir); end
if ~exist(fig_dir,'dir'), mkdir(fig_dir); end
perform_clustering = true;
nPigmentClusters = 3;
nExamples = 3;
peak_list = [410 434 451 474 496 524 560 594 634 658 676 700];

%% 2. Load phytoplankton absorption (m^-1)
[~, aph, wl, aphunc, wlunc, metaTbl] = load_aph_excel(input_file);
wl = wl(:)';
fprintf('Loaded %d spectra at %d wavelengths.\n',size(aph,1),numel(wl));

%% 3. Gaussian decomposition (original function, no AC-S correction)
[amps, compspec, sumspec] = spectral_decomp_aph(wl,aph,wlunc,aphunc,0);
assert(size(amps,2)==numel(peak_list),'Unexpected number of Gaussian components.');
G = array2table(amps,'VariableNames',compose('agaus_%d_newpeaks',peak_list));

%% 4. Spectral reconstruction diagnostics (410-700 nm only)
n = size(aph,1);
RMSE = nan(n,1); R2 = nan(n,1);
residual = aph-sumspec;
for i=1:n
    m = wl>=410 & wl<=700 & isfinite(aph(i,:)) & isfinite(sumspec(i,:));
    if nnz(m)<2, continue; end
    y=aph(i,m); e=residual(i,m);
    RMSE(i)=sqrt(mean(e.^2));
    sst=sum((y-mean(y)).^2);
    if sst>0, R2(i)=1-sum(e.^2)/sst; end
end
fitTbl=table(RMSE,R2,'VariableNames',{'Reconstruction_RMSE_m_inv','Reconstruction_R2'});
writetable([metaTbl,G,fitTbl],fullfile(out_dir,'gaussian_amplitudes.csv'));
% Choose examples spanning the measured absorption at the nearest 676 nm band.
[~,j676]=min(abs(wl-676));
valid=find(isfinite(RMSE) & isfinite(aph(:,j676)));
[~,ord]=sort(aph(valid,j676)); valid=valid(ord);
if ~isempty(valid)
    idx=valid(unique(round(linspace(1,numel(valid),min(nExamples,numel(valid))))));
    band=wl>=410 & wl<=700;
    f=figure('Color','w','Position',[100 100 1100 300*numel(idx)]);
    tiledlayout(numel(idx),2,'TileSpacing','compact','Padding','compact');
    for k=1:numel(idx)
        i=idx(k);
        nexttile; hold on;
        h=plot(wl(band),compspec(band,:,i),'LineWidth',0.8);
        hm=plot(wl(band),aph(i,band),'k-','LineWidth',1.8);
        hr=plot(wl(band),sumspec(i,band),'r--','LineWidth',1.8);
        legend([hm hr h(1)],{'Measured','Sum of Gaussians','Individual Gaussians'},'Location','best');
        xlabel('Wavelength (nm)'); ylabel('a_{ph} (m^{-1})');
        title(sprintf('Input row %d | RMSE %.3g | R^2 %.3f',i,RMSE(i),R2(i)));
        nexttile; plot(wl(band),residual(i,band),'k-'); yline(0,'--');
        xlabel('Wavelength (nm)'); ylabel('Measured - reconstructed (m^{-1})');
        title(sprintf('Residuals: input row %d',i));
    end
    exportgraphics(f,fullfile(fig_dir,'gaussian_reconstruction_examples.png'),'Resolution',300);
end

%% 5. Retrieve pigments with the calibrated shape-magnitude MLR
[pigTbl,modelInfo]=predict_pigments_from_gaussians(G,model_file,tchla_file);
fprintf('Valid MLR predictor rows: %d / %d\n',modelInfo.n_valid_predictor_rows,n);

%% 6. Export retrievals before optional analyses
resultsTbl=[metaTbl,G,fitTbl,pigTbl];
writetable([metaTbl,pigTbl],fullfile(out_dir,'pigment_concentrations.csv'));
writetable(resultsTbl,fullfile(out_dir,'gaussian_pigment_predictions.csv'));
writetable(resultsTbl,fullfile(out_dir,'gaussian_pigment_predictions.xlsx'));

%% 7. Explore retrieved relative pigment composition
pigNames=setdiff(pigTbl.Properties.VariableNames,{'TChla'},'stable');
P=pigTbl{:,pigNames}; S=sum(P,2);
valid=all(isfinite(P)&P>0,2)&isfinite(S)&S>0;
fractions=nan(size(P)); fractions(valid,:)=P(valid,:)./S(valid);
if any(valid)
    f=figure('Color','w','Position',[100 100 1200 500]);
    % Fixed, distinct colors for the 13 diagnostic pigments (no cycling).
    palette = [
        0.122 0.467 0.706; % blue
        1.000 0.498 0.055; % orange
        0.173 0.627 0.173; % green
        0.839 0.153 0.157; % red
        0.580 0.404 0.741; % purple
        0.549 0.337 0.294; % brown
        0.890 0.467 0.761; % pink
        0.498 0.498 0.498; % gray
        0.737 0.741 0.133; % olive
        0.090 0.745 0.812; % cyan
        0.980 0.780 0.180; % gold
        0.100 0.300 0.280; % dark teal
        0.420 0.120 0.300  % burgundy
    ];
    assert(numel(pigNames)<=size(palette,1),'Not enough unique pigment colors.');
    bars=bar(find(valid),100*fractions(valid,:),'stacked','EdgeColor','none');
    for k=1:numel(bars)
        bars(k).FaceColor=palette(k,:);
    end
    xlabel('Input row'); ylabel('Relative pigment composition (%)'); ylim([0 100]);
    legend(pigNames,'Location','eastoutside','Interpreter','none');
    exportgraphics(f,fullfile(fig_dir,'relative_pigment_composition.png'),'Resolution',300);
end

%% 8. Optional hierarchical clustering of retrieved pigment fractions
if perform_clustering
    [clusterTbl,ratioTbl]=cluster_pigments_stations(pigTbl,nPigmentClusters,fig_dir);
    % Pigment cluster membership is exported separately by the function.
    % Do not interpret pigment cluster labels as station cluster assignments.
    writetable([metaTbl,ratioTbl],fullfile(out_dir,'pigment_fractions_with_metadata.csv'));
    writetable([metaTbl,clusterTbl(:,{'ValidForClustering'})], ...
        fullfile(out_dir,'clustering_valid_rows.csv'));
end
fprintf('\nDone. Tables: %s\nFigures: %s\n',out_dir,fig_dir);
