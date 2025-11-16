set(0,'DefaultFigureVisible','off'); % Force MATLAB to not display generated figures
set(0,'DefaultFigureRenderer','painters');

% ------------- 1) Extract expression from celldata_miRNAs_4analysis -------
celldata_miRNAs_4analysis;     % cell array

sampleNames = string(celldata_miRNAs_4analysis(1, 2:end));
geneNames = string(celldata_miRNAs_4analysis(2:end, 1));
mainData = celldata_miRNAs_4analysis(2:end, 2:end);

mainDataDouble = cellfun(@(v) double(string(v)), mainData);  % M × N (double)
mainDataTransposed = mainDataDouble.';

studyID = string(tbl_clinical.('Study ID'));

% Pull the Type column and normalize to the 4 requested categories
Type = categorical(string(tbl_clinical.Type), ...
                   ["Pancreatic","Ileal","Appendiceal","Rectal"]);

Xstd = zscore(mainDataTransposed, 0, 1);  % z-score each miRNA across samples
perplexity = min(30, max(5, floor(size(mainDataTransposed,1)/3)));
rng(42);
Y = tsne(Xstd, 'NumDimensions', 2, ...
    'Perplexity', 10, ...
    'Exaggeration', 6, ...
    'LearnRate', 300, ...
    'Distance', 'correlation', ...
    'NumPCAComponents', 50, ...
    'Standardize', false);

fig = figure('Color','w'); hold on;
cats = categories(Type);
cols = lines(numel(cats));
for k = 1:numel(cats)
    idx = (Type == cats{k});
    scatter(Y(idx,1), Y(idx,2), 50, 'MarkerFaceColor', cols(k,:), ...
        'MarkerEdgeColor', 'k', 'DisplayName', sprintf('%s (n=%d)', cats{k}, sum(idx)), ...
        'MarkerFaceAlpha', 0.9);
end
box on; grid on;
xlabel('t-SNE 1'); ylabel('t-SNE 2');
title('GI-NET t-SNE (normalized miRNA expression)');
legend('Location','best'); hold off;
exportgraphics(fig, 'Step1_TSNE.png', 'Resolution', 300);



