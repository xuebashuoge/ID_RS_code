function bl_setup()
% Paths for the baseline runners: this folder, fixed_task and its helpers.
here=fileparts(mfilename('fullpath'));
addpath(here); addpath(fullfile(fileparts(here),'fixed_task'));
ft_setup();
end
