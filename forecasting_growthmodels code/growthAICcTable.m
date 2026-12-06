function T = growthAICcTable(rows)
T = array2table([rows rows(:,3:4)], 'VariableNames', ...
    {'time','AICc','AICc part1','AICc part2','numparams','neg2_log_likelihood','complexity_penalty'});
end
