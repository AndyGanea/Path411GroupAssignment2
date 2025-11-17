locationLabel = lower(string(tbl_clinical.Location));

isForegut = locationLabel == "foregut";
isMidgut  = locationLabel == "midgut";
useIdx = isForegut | isMidgut;

mainDataLocationSubset = mainDataTransposed(useIdx, :);
locationLabelSubset = locationLabel(useIdx);
locationLabelSubsetCategorical = categorical(locationLabelSubset, ["foregut","midgut"]);  % response for fscchi2
typeLabelSubset = string(tbl_clinical.Type(useIdx));
gradeLabelSubset = string(tbl_clinical.Grade(useIdx));

%% --- Prepare predictors for fscchi2 -------------------------------------
% fscchi2 requires nonnegative predictors. The normalized data are
% nonnegative, but to be safe we shift any small negative numerical noise.

minPerFeature = min(mainDataLocationSubset, [], 1);
shift = max(0, -minPerFeature);
mainDataSubsetInput = mainDataLocationSubset + shift;

[featureIndices, importanceScores] = fscchi2(mainDataSubsetInput, locationLabelSubsetCategorical);

%% --- Plot predictor importance (sorted) ---------------------------------
topIdx  = featureIndices(1:30);      % indices of selected miRNAs
topGenes = geneNames(topIdx);

[~, sortedOrder] = sort(importanceScores(featureIndices), 'descend');
sortedScores = importanceScores(featureIndices(sortedOrder));

fig = figure('Color','w','Position',[100 100 900 400]);
bar(sortedScores);
xlim([0 250]);  % visualize first ~30 features clearly
set(gca,'XTick',1:250, 'XTickLabel', topGenes, ...
        'XTickLabelRotation', 90, 'FontSize', 9);
ylabel('fscchi2 importance score');
title('Top miRNAs discriminating foregut vs midgut (fscchi2)');
grid on;
exportgraphics(fig, 'Step3_PredictorImportance.png', 'Resolution', 300);


%% --- Re-log2 + median-center on selected subset -------------------------
mainDataTopGenes = mainDataLocationSubset(:, topIdx);
topGenesMedianCentered = log2(mainDataTopGenes + 1e-10) - median(log2(mainDataTopGenes + 1e-10), 1);
topGenesTransposed = topGenesMedianCentered.';

%% --- Hierarchical clustering of samples using selected miRNAs -----------
distSamples_sel = pdist(topGenesTransposed.', 'correlation');
Z_sel           = linkage(distSamples_sel, 'average');
leafOrder_sel   = optimalleaforder(Z_sel, distSamples_sel);

% Choose number of sample clusters; 2 is natural for foregut vs midgut
k_sel      = 2;
clusterID_sel = cluster(Z_sel, 'maxclust', k_sel);
distCut_sel   = median(Z_sel(end-k_sel+2:end, 3));   % distance threshold

%% --- Plot & export: labelled by Type ------------------------------------
plotSampleCluster(topGenesTransposed, Z_sel, leafOrder_sel, typeLabelSubset, ...
                  clusterID_sel, distCut_sel, ...
                  'Foregut vs midgut (selected miRNAs) — labelled by Type', ...
                  'Step3_ForeMid_Type.png');

%% --- Plot & export: labelled by Grade -----------------------------------
plotSampleCluster(topGenesTransposed, Z_sel, leafOrder_sel, gradeLabelSubset, ...
                  clusterID_sel, distCut_sel, ...
                  'Foregut vs midgut (selected miRNAs) — labelled by Grade', ...
                  'Step3_ForeMid_Grade.png');


function plotSampleCluster(D, Z, leafOrder, labels, clusterID, distCut, ...
                           figTitle, outFile)
    if nargin < 8, outFile = ''; end
    nSamples = numel(leafOrder);
    clusterID_ordered = clusterID(leafOrder);
    k = max(clusterID_ordered);
    clusterColors = lines(k);

    fig = figure('Color','w','Position',[100 100 900 750]);

    % Dendrogram
    ax1 = subplot(5,1,1);
    dendrogram(Z, 0, 'ColorThreshold', distCut, 'Reorder', leafOrder);
    set(ax1,'XTick',[],'XTickLabel',[]);
    ylabel(ax1,'Height');
    title(ax1, figTitle);

    % Cluster bar
    ax2 = subplot(5,1,2);
    imagesc(clusterID_ordered');
    colormap(ax2, clusterColors);
    set(ax2,'XTick',[],'YTick',[]);
    ylabel(ax2,'Cluster');

    % Heatmap
    ax3 = subplot(5,1,3:5);
    imagesc(D(:, leafOrder));
    colormap(ax3, redbluecmap);
    clim(ax3, [-3 3]);
    colorbar('peer', ax3);
    set(ax3,'XTick',1:nSamples, ...
            'XTickLabel', labels(leafOrder), ...
            'XTickLabelRotation', 90);
    ylabel(ax3,'miRNAs');

    if ~isempty(outFile)
        exportgraphics(fig, outFile, 'Resolution', 300);
        fprintf('Saved figure to %s\n', outFile);
    end
end

%% Quick Setup for Classification
miRNANames = cellstr(topGenes);
XTable = array2table(topGenesMedianCentered, 'VariableNames', miRNANames);
ClassificationTable = addvars(XTable, locationLabelSubsetCategorical, 'NewVariableNames', 'Location');
set(0,'DefaultFigureVisible','on');



