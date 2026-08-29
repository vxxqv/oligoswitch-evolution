function estimate_fes(input_csv, output_csv, temperature_kelvin, distance_bins, angle_bins)
% Estimate a two-dimensional free-energy surface from collective variables.
% Input columns must include distance_angstrom and angle_degrees.
data = readtable(input_csv);
[counts, distance_edges, angle_edges] = histcounts2( ...
    data.distance_angstrom, data.angle_degrees, distance_bins, angle_bins);
probability = counts ./ sum(counts, 'all');
positive = probability(probability > 0);
pseudocount = min(positive) / 2;
probability(probability == 0) = pseudocount;
kB = 0.00831446261815324; % kJ mol^-1 K^-1
free_energy = -kB * temperature_kelvin .* log(probability);
free_energy = free_energy - min(free_energy, [], 'all');
distance_center = (distance_edges(1:end-1) + distance_edges(2:end)) / 2;
angle_center = (angle_edges(1:end-1) + angle_edges(2:end)) / 2;
[D, A] = ndgrid(distance_center, angle_center);
result = table(D(:), A(:), counts(:), probability(:), free_energy(:), ...
    'VariableNames', {'distance_angstrom','angle_degrees','count','probability','free_energy_kj_mol'});
writetable(result, output_csv);
end
