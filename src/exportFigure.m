function exportFigure(fig, file, varargin)
% EXPORTFIGURE  Export a figure with typographic minus signs and en dashes, as in the article.
%   exportFigure(fig, file, Name=Value...) applies the journal's conventions to the tick labels,
%   colour-bar labels, titles, axis labels, text objects and legends of FIG, and then calls
%   exportgraphics(fig, file, Name=Value...):
%     * a hyphen-minus before a number becomes a minus sign (U+2212):   -0.2  ->  −0.2
%     * a spaced hyphen (subtraction) becomes a minus sign:            T - NT  ->  T − NT
%     * a hyphen between two numbers becomes an en dash (U+2013):      4-14 Hz ->  4–14 Hz
%   Hyphens inside words (non-target, Grand-average) are not changed. Text objects that use
%   the LaTeX interpreter are skipped. Tick labels are frozen (TickLabelMode = "manual"), so
%   call this function only after the figure is complete.

fixFigure(fig);
exportgraphics(fig, file, varargin{:});
end

function fixFigure(fig)
for a = reshape(findall(fig, "-isa", "matlab.graphics.axis.Axes"), 1, [])
    for r = ["XAxis" "YAxis" "ZAxis"]
        for rr = reshape(a.(r), 1, [])
            if ~isempty(rr.TickLabels), rr.TickLabels = fixStr(rr.TickLabels); end
        end
    end
end
for c = reshape(findall(fig, "-isa", "matlab.graphics.illustration.ColorBar"), 1, [])
    if ~isempty(c.TickLabels), c.TickLabels = fixStr(c.TickLabels); end
end
for t = reshape(findall(fig, "Type", "text"), 1, [])
    if isprop(t, "Interpreter") && t.Interpreter == "latex", continue, end
    if ~isempty(t.String), t.String = fixStr(t.String); end
end
for L = reshape(findall(fig, "-isa", "matlab.graphics.layout.TiledChartLayout"), 1, [])
    for pr = ["Title" "Subtitle" "XLabel" "YLabel"]
        if isprop(L, pr) && ~isempty(L.(pr).String), L.(pr).String = fixStr(L.(pr).String); end
    end
end
for l = reshape(findall(fig, "-isa", "matlab.graphics.illustration.Legend"), 1, [])
    l.String = fixStr(l.String);
end
end

function s = fixStr(s)
if iscell(s)
    s = cellfun(@fixStr, s, "UniformOutput", false);
    return
end
wasChar = ischar(s);
s = string(s);
minus = string(char(8722));
s = regexprep(s, "(?<=\d)-(?=\d)", char(8211));                 % 4-14   -> 4–14
s = strrep(s, " - ", " " + minus + " ");                         % T - NT -> T − NT
s = regexprep(s, "^-(?=\.?\d)", minus);                          % -0.2   -> −0.2
% (MATLAB regexes do not accept a character class inside a lookbehind, hence the alternation)
s = regexprep(s, "(?<=( |\(|\[|=|,|:))-(?=\.?\d)", minus);       % (-0.2, = -1 -> (−0.2, = −1
if wasChar, s = char(s); end
end
