function save_fig(fig, name)
%SAVE_FIG Save a figure as PNG (300 dpi) into the results/figures folder.
here = fileparts(mfilename('fullpath'));
out = fullfile(here, '..', 'results', 'figures');
if ~exist(out, 'dir'), mkdir(out); end
print(fig, fullfile(out, [name '.png']), '-dpng', '-r200');
end
