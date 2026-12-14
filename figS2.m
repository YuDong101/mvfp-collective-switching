% figS2: independent numerical reproduction of the corresponding paper figure.
% Set lightValidation=true for a reduced engineering check, not paper results.
lightValidation=false;
if exist('MVFP_LIGHT_VALIDATION','var'), lightValidation=logical(MVFP_LIGHT_VALIDATION); end
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'function'));
cfg=release_config(lightValidation);
cfg.outputDir=fullfile(root,'generated_figures');
if cfg.light, cfg.outputDir=fullfile(cfg.outputDir,'light'); end
if ~isfolder(cfg.outputDir), mkdir(cfg.outputDir); end
result=reproduce_figS2(cfg);
