function [spikeCl, spikeT, spikeTemps, clGroup, cID] = load_spike_times_new(phyPath, npFs)
%LOAD_SPIKE_TIMES Summary of this function goes here
%   Detailed explanation goes here

% Get the spike times
spikeSamp = readNPY(fullfile(phyPath, 'spike_times.npy'));
spikeT = double(spikeSamp) / npFs;

spikeCl = readNPY(fullfile(phyPath, 'spike_clusters.npy'));
spikeTemps = readNPY(fullfile(phyPath, 'spike_templates.npy'));

t = readtable(fullfile(phyPath, 'cluster_group.tsv'), ...
     'FileType', 'text');
clGroup = t.group;
cID = t.cluster_id;

infoFile = fullfile(phyPath, 'cluster_info.tsv');
if all(strcmp(clGroup, 'unsorted')) && isfile(infoFile)      % cluster_group.tsv never curated
    ti = readtable(infoFile, 'FileType', 'text', 'Delimiter', '\t', 'VariableNamingRule', 'preserve');
    [~, j] = ismember(cID, ti.cluster_id);                   % match rows by cluster ID
    clGroup = ti.group(j);
    warning('cluster_group.tsv is all ''unsorted''; using labels from cluster_info.tsv');
end

end

