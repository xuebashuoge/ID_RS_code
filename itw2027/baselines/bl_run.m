function bl_run(manifest,index,out)
% Run task index (zero-based, the Slurm array index) of a manifest.
bl_setup();
tasks=jsondecode(fileread(manifest));
if iscell(tasks), task=tasks{index+1}; else, task=tasks(index+1); end
fprintf('Task %d: %s\n',index,jsonencode(task));
switch task.kind
    case 'noiseless', bl_noiseless(task,out);
    case 'noisy', bl_noisy(task,out);
    otherwise, error('BL:Kind','Unknown task kind %s',task.kind);
end
end
