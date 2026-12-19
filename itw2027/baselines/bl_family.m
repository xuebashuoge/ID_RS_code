function d=bl_family(task,G)
% Fixed-task configuration of the paper (support, sampling, labels).
if nargin<2, G=540; end
params=struct();
if isfield(task,'m'), params.m=task.m; end
if isfield(task,'rank_threshold'), params.rank_threshold=task.rank_threshold; end

d=ft_config(task.family,task.nt,G,params);
end
