# Plot models on any two or three metrics, static or interactive

One function for every view of a model comparison: choose the metrics
for the axes (e.g. bias against AUC, MAEbal against AUC, or AUC, MAEbal
and bias in 3-D), and whether the plot is a static `ggplot` or an
interactive one (package `plotly`) that can be rotated, zoomed and
hovered over in the RStudio viewer or a browser, and saved as an HTML
file.

## Usage

``` r
plot_models(
  object,
  x = NULL,
  y = NULL,
  z = NULL,
  interactive = !is.null(z),
  zoom = FALSE,
  labels = TRUE,
  error_bars = TRUE,
  bar_colour = "#c8553d",
  directions = NULL,
  file = NULL,
  browse = interactive(),
  width = 2100,
  height = 1500,
  base_size = 12
)
```

## Arguments

- object:

  Output of
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  or
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
  or any data.frame with a `model` column and one column per metric.

- x, y, z:

  Metrics (column names) for the axes. Default: the second and first
  criterion of `object` (e.g. MAE and AUC). `z` adds a third axis (3-D,
  interactive).

- interactive:

  Draw with `plotly` (default `TRUE` for 3-D, `FALSE` for 2-D).

- zoom:

  For static 2-D plots: `TRUE` to show only the region of the best
  models, or axis limits; see
  [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md).

- labels:

  Show model names.

- error_bars:

  Draw error bars (bootstrap intervals, else +/- 1 SD).

- bar_colour:

  Colour of the error bars.

- directions:

  Optional named vector of directions for metrics the package does not
  know, e.g. `c(fossil_AUC_deep = "max")` (`"max"`, `"min"`, `"zero"` or
  `"one"`). Known: the criteria of `object`, AUC, MAE, MAEbal, bias,
  TSS, Boyce, calibration_slope, calibration_intercept, brier,
  Boyce_smooth and any column ending in `_AUC*`, `_sens`, `_lift`
  (higher is better) or `_area` (lower is better).

- file:

  Optional file(s) to save the plot to. Interactive plots: an `.html`
  file. Static plots: e.g. `"fig.pdf"` or `c("fig.png", "fig.pdf")`; a
  name without extension is saved as PNG and PDF.

- browse:

  Open the saved file in the web browser.

- width, height:

  Size of the saved figure in pixels (PDF and SVG at 300 pixels per
  inch).

- base_size:

  Base font size of static plots.

## Value

A `ggplot` (static) or `plotly` object (interactive). Printing an
interactive plot opens it in the RStudio viewer or the browser.

## Details

- With two metrics and `interactive = FALSE`, the plot is the same as
  [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md)
  (for
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  output) or
  [`plot_pareto()`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md)
  (for
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  output), including `zoom`.

- With `z`, the plot is 3-D and always interactive.

Axes are oriented so that better is always away from the origin ("lower
is better" axes are reversed). Colours show the selection (selected /
not selected) or, for a bootstrapped evaluation, the share of resamples
in which the model was on the Pareto front; circles are Pareto-front
models and squares dominated ones. Bars show the SD across runs
(`<metric>_sd`) or the bootstrap intervals (`<metric>_lower`,
`<metric>_upper`) when present.

## Examples

``` r
df <- data.frame(model = c("GLM", "GBM", "RF", "MAXNET", "SRE"),
                 AUC = c(0.918, 0.919, 0.912, 0.918, 0.701),
                 MAEbal = c(0.218, 0.236, 0.204, 0.332, 0.299),
                 bias = c(-0.04, -0.05, -0.02, 0.10, -0.18),
                 TSS = c(0.70, 0.71, 0.57, 0.71, 0))
sel <- select_models(df, criteria = c(AUC = "max", MAEbal = "min"),
                     plot = FALSE)
plot_models(sel, x = "bias", y = "AUC")

plot_models(sel, x = "MAEbal", y = "AUC", zoom = TRUE)

if (requireNamespace("plotly", quietly = TRUE)) {
  plot_models(sel, x = "MAEbal", y = "AUC", z = "bias")    # 3-D
}

{"x":{"visdat":{"1e317c638235":["function () ","plotlyVisDat"],"1e3110ecb2b1":["function () ","data"],"1e317f9ada7b":["function () ","data"],"1e3172396bcf":["function () ","data"],"1e311cff33c0":["function () ","data"]},"cur_data":"1e311cff33c0","attrs":{"1e3110ecb2b1":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":0.20399999999999999,"y":0.91200000000000003,"type":"scatter3d","mode":"markers+text","text":"RF","textposition":"top center","hovertext":"<b>RF<\/b><br>MAEbal: 0.204<br>AUC: 0.912<br>bias: -0.020<br>Not selected, Pareto front","hoverinfo":"text","name":"Not selected, Pareto front","marker":{"symbol":"circle","size":6,"color":"#a3a39e","line":{"color":"white","width":1}},"error_x":{"visible":false},"error_y":{"visible":false},"z":-0.02,"error_z":{"visible":false},"inherit":true},"1e317f9ada7b":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":0.29899999999999999,"y":0.70099999999999996,"type":"scatter3d","mode":"markers+text","text":"SRE","textposition":"top center","hovertext":"<b>SRE<\/b><br>MAEbal: 0.299<br>AUC: 0.701<br>bias: -0.180<br>Not selected, Dominated","hoverinfo":"text","name":"Not selected, Dominated","marker":{"symbol":"square","size":6,"color":"#a3a39e","line":{"color":"white","width":1}},"error_x":{"visible":false},"error_y":{"visible":false},"z":-0.17999999999999999,"error_z":{"visible":false},"inherit":true},"1e3172396bcf":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":[0.23599999999999999,0.218],"y":[0.91900000000000004,0.91800000000000004],"type":"scatter3d","mode":"markers+text","text":["GBM","GLM"],"textposition":"top center","hovertext":["<b>GBM<\/b><br>MAEbal: 0.236<br>AUC: 0.919<br>bias: -0.050<br>Selected, Pareto front","<b>GLM<\/b><br>MAEbal: 0.218<br>AUC: 0.918<br>bias: -0.040<br>Selected, Pareto front"],"hoverinfo":"text","name":"Selected, Pareto front","marker":{"symbol":"circle","size":6,"color":"#1c5cab","line":{"color":"white","width":1}},"error_x":{"visible":false},"error_y":{"visible":false},"z":[-0.050000000000000003,-0.040000000000000001],"error_z":{"visible":false},"inherit":true},"1e311cff33c0":{"alpha_stroke":1,"sizes":[10,100],"spans":[1,20],"x":0.33200000000000002,"y":0.91800000000000004,"type":"scatter3d","mode":"markers+text","text":"MAXNET","textposition":"top center","hovertext":"<b>MAXNET<\/b><br>MAEbal: 0.332<br>AUC: 0.918<br>bias: 0.100<br>Selected, Dominated","hoverinfo":"text","name":"Selected, Dominated","marker":{"symbol":"square","size":6,"color":"#1c5cab","line":{"color":"white","width":1}},"error_x":{"visible":false},"error_y":{"visible":false},"z":0.10000000000000001,"error_z":{"visible":false},"inherit":true}},"layout":{"margin":{"b":40,"l":60,"t":25,"r":10},"title":"Models: MAEbal / AUC / bias","scene":{"xaxis":{"title":"MAEbal (lower is better)","zeroline":false,"autorange":"reversed"},"yaxis":{"title":"AUC (higher is better)","zeroline":false},"zaxis":{"title":"bias (closer to 0 is better)","zeroline":false}},"hovermode":"closest","showlegend":true},"source":"A","config":{"modeBarButtonsToAdd":["hoverclosest","hovercompare"],"showSendToCloud":false},"data":[{"x":[0.20399999999999999],"y":[0.91200000000000003],"type":"scatter3d","mode":"markers+text","text":"RF","textposition":"top center","hovertext":"<b>RF<\/b><br>MAEbal: 0.204<br>AUC: 0.912<br>bias: -0.020<br>Not selected, Pareto front","hoverinfo":"text","name":"Not selected, Pareto front","marker":{"color":"#a3a39e","symbol":"circle","size":6,"line":{"color":"white","width":1}},"error_x":{"color":"rgba(31,119,180,1)","visible":false},"error_y":{"color":"rgba(31,119,180,1)","visible":false},"z":[-0.02],"error_z":{"visible":false},"line":{"color":"rgba(31,119,180,1)"},"frame":null},{"x":[0.29899999999999999],"y":[0.70099999999999996],"type":"scatter3d","mode":"markers+text","text":"SRE","textposition":"top center","hovertext":"<b>SRE<\/b><br>MAEbal: 0.299<br>AUC: 0.701<br>bias: -0.180<br>Not selected, Dominated","hoverinfo":"text","name":"Not selected, Dominated","marker":{"color":"#a3a39e","symbol":"square","size":6,"line":{"color":"white","width":1}},"error_x":{"color":"rgba(255,127,14,1)","visible":false},"error_y":{"color":"rgba(255,127,14,1)","visible":false},"z":[-0.17999999999999999],"error_z":{"visible":false},"line":{"color":"rgba(255,127,14,1)"},"frame":null},{"x":[0.23599999999999999,0.218],"y":[0.91900000000000004,0.91800000000000004],"type":"scatter3d","mode":"markers+text","text":["GBM","GLM"],"textposition":["top center","top center"],"hovertext":["<b>GBM<\/b><br>MAEbal: 0.236<br>AUC: 0.919<br>bias: -0.050<br>Selected, Pareto front","<b>GLM<\/b><br>MAEbal: 0.218<br>AUC: 0.918<br>bias: -0.040<br>Selected, Pareto front"],"hoverinfo":["text","text"],"name":"Selected, Pareto front","marker":{"color":"#1c5cab","symbol":"circle","size":6,"line":{"color":"white","width":1}},"error_x":{"color":"rgba(44,160,44,1)","visible":false},"error_y":{"color":"rgba(44,160,44,1)","visible":false},"z":[-0.050000000000000003,-0.040000000000000001],"error_z":{"visible":false},"line":{"color":"rgba(44,160,44,1)"},"frame":null},{"x":[0.33200000000000002],"y":[0.91800000000000004],"type":"scatter3d","mode":"markers+text","text":"MAXNET","textposition":"top center","hovertext":"<b>MAXNET<\/b><br>MAEbal: 0.332<br>AUC: 0.918<br>bias: 0.100<br>Selected, Dominated","hoverinfo":"text","name":"Selected, Dominated","marker":{"color":"#1c5cab","symbol":"square","size":6,"line":{"color":"white","width":1}},"error_x":{"color":"rgba(214,39,40,1)","visible":false},"error_y":{"color":"rgba(214,39,40,1)","visible":false},"z":[0.10000000000000001],"error_z":{"visible":false},"line":{"color":"rgba(214,39,40,1)"},"frame":null}],"highlight":{"on":"plotly_click","persistent":false,"dynamic":false,"selectize":false,"opacityDim":0.20000000000000001,"selected":{"opacity":1},"debounce":0},"shinyEvents":["plotly_hover","plotly_click","plotly_selected","plotly_relayout","plotly_brushed","plotly_brushing","plotly_clickannotation","plotly_doubleclick","plotly_deselect","plotly_afterplot","plotly_sunburstclick"],"base_url":"https://plot.ly"},"evals":[],"jsHooks":[]}
```
