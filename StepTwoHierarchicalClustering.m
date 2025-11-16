typeLabels = string(Type);
gradeLabels = string(tbl_clinical.Grade);
set(0,'DefaultFigureVisible','off'); % Force MATLAB to not display generated figures
set(0,'DefaultFigureRenderer','painters');

% ---------- 1) Log transform + median-center per gene ----------
% Use a small pseudocount to avoid log(0); data are positive normalized
mainDataLog = log2(mainDataTransposed + 1e-10);

mainDataMedianCenter = mainDataLog - median(mainDataLog, 1);

medianCenterDataTransposed = mainDataMedianCenter.';

%% 1) Compute sample dendrogram (correlation + average linkage)
distSamples = pdist(medianCenterDataTransposed.', 'correlation');      % distance between samples
Z           = linkage(distSamples, 'average');% hierarchical tree
leafOrder   = optimalleaforder(Z, distSamples);

% Choose number of sample clusters and corresponding distance threshold
k         = 3;
clusterID = cluster(Z, 'maxclust', k);             % N-sample vector (1..k)
distCut   = median(Z(end-k+2:end, 3));             % average of last k-1 merges

%% --- 3) Plot samples clustered, labeled by Type (and export) ------------
plotSampleCluster(medianCenterDataTransposed, Z, leafOrder, ...
                  typeLabels, clusterID, distCut, ...
                  'Hierarchical clustering of samples (labelled by Type)', ...
                  'Step2_TypeCluster.png');

% Choose number of sample clusters and corresponding distance threshold
k         = 2;
clusterID = cluster(Z, 'maxclust', k);             % N-sample vector (1..k)
distCut   = median(Z(end-k+2:end, 3));             % average of last k-1 merges
    

%% --- 4) Plot samples clustered, labeled by Grade (and export) -----------
plotSampleCluster(medianCenterDataTransposed, Z, leafOrder, ...
                  gradeLabels, clusterID, distCut, ...
                  'Hierarchical clustering of samples (labelled by Grade)', ...
                  'Step2_GradeCluster.png');



% ========================================================================
% Helper function: sample-only clustering figure with colored clusters
% ========================================================================
function plotSampleCluster(D, Z, leafOrder, labels, clusterID, distCut, ...
                           figTitle, outFile)

    if nargin < 8
        outFile = '';                          % no export if filename missing
    end

    % D: genes x samples (features x samples)
    % Z: linkage matrix for samples
    % leafOrder: ordering of samples for visualization
    % labels: string vector of length N (Type or Grade)
    % clusterID: N x 1 integers in 1..k
    % distCut: height at which to color dendrogram branches

    nSamples = numel(leafOrder);
    clusterID_ordered = clusterID(leafOrder);
    k = max(clusterID_ordered);
    clusterColors = lines(k);                  % distinct colours for clusters

    fig = figure('Color','w','Position',[100 100 900 750]);

    % --- Top: sample dendrogram with colored branches --------------------
    ax1 = subplot(5,1,1);
    [~,~,perm] = dendrogram(Z, 0, ...
        'ColorThreshold', distCut, ...
        'Reorder', leafOrder);              % perm identical to leafOrder
    set(ax1,'XTick',[],'XTickLabel',[]);
    ylabel(ax1,'Height');
    title(ax1, figTitle);

    % --- Middle: 1-row color bar for sample clusters ---------------------
    ax2 = subplot(5,1,2);
    imagesc(clusterID_ordered');              % 1 x N row
    colormap(ax2, clusterColors);
    set(ax2,'XTick',[],'YTick',[]);
    ylabel(ax2,'Cluster');

    % --- Bottom: heatmap ordered by dendrogram ---------------------------
    ax3 = subplot(5,1,3:5);
    imagesc(D(:, leafOrder));                 % genes x ordered samples
    colormap(ax3, redbluecmap);               % diverging colormap
    clim(ax3, [-3 3]);                       % good range for log2 centered data
    colorbar('peer', ax3);
    set(ax3,'XTick',1:nSamples, ...
            'XTickLabel', labels(leafOrder), ...
            'XTickLabelRotation', 90);
    ylabel(ax3,'miRNAs');

    % --- Export figure if filename provided ------------------------------
    if ~isempty(outFile)
        exportgraphics(fig, outFile, 'Resolution', 300);
        fprintf('Saved figure to %s\n', outFile);
    end
end