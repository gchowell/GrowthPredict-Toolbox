function prefix = growthRtFolder(folder,type,mu,variance,write)
% Different generation intervals must never reuse one another's results.
if type~=1, variance=0; end % Only gamma distributions use the variance input.
gi = double([type mu variance]);
key = reshape(num2hex(gi(:)).',1,[]);
prefix = [fullfile(folder,'generation_intervals',key) filesep];
file = fullfile(prefix,'settings.mat');
[~,id] = fileparts(regexprep(folder,'[/\\]+$',''));
settings = struct('run',id,'distribution',type,'mean',mu,'variance',variance,'units','input time steps');
if write
    if ~isfolder(prefix), mkdir(prefix); end
    save(file,'settings','-mat');
else
    if isfile(file)
        S = load(file,'settings');
        if isequaln(S.settings,settings), return, end
    end
    error('GrowthPredict:GenerationInterval', ...
        'Run plotFit_ReproductionNumber with the requested generation interval first.');
end
end
