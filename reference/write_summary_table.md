# Write assessment summary to a csv file

Creates a data frame summarising the assessment of each time series and
writes it to a csv file. The summary includes:

- meta-data such as the monitoring location and number of years of data
  for each time series

- the temporal trend assessments (p-values and trend estimates for full
  and recent periods)

- the status assessments (reported if thresholds have been specified)

- the fitted values in the last monitoring year with associated upper
  one-sided 95% confidence limits

- (optionally) power metrics associated with the trend assessment

- (optionally) a symbology summarising the trend (shape) and status
  (colour) of each time series

  

## Usage

``` r
write_summary_table(
  harsat_obj,
  output_file = NULL,
  output_dir = ".",
  export = TRUE,
  threshold_groups = NULL,
  collapse_AC = lifecycle::deprecated(),
  extra_output = NULL,
  symbology = NULL,
  symbology_control = list(),
  determinandGroups = NULL,
  timestamp = FALSE,
  append = FALSE
)
```

## Arguments

- harsat_obj:

  A harsat object following a call to `run_assessment`.

- output_file:

  The name of the output csv file. If using NULL, the file will be
  called `biota_summary.csv`, `sediment_summary.csv` or
  `water_summary.csv` as appropriate. By default the file will be
  written to the working directory. If a file name is provided, a path
  to the output file can also be provided (e.g. using `file.path`). The
  \`output_dir“ option can also be used to specify the output file
  directory.

- output_dir:

  The output directory for `output_file`. The default is the working
  directory. Any file path provided in `output_file`, will be appended
  to `output_dir`. The resulting output directory must already exist.

- export:

  Logical. `TRUE` (the default) writes the summary table to a csv file.
  `FALSE` returns the summary table as an R object (and does not write
  to a csv file).

- threshold_groups:

  A list that allows thresholds that essentially represent the same
  thing (e.g. Environmental Quality Standards and Environmental
  Assessment Criteria) to be reported together. See examples.

- collapse_AC:

  **\[deprecated\]** Use `threshold_groups` instead.

- extra_output:

  A character vector specifying extra summary metrics to be included in
  the output. Currently only recognises "power"
  (`extra_output = "power"`) which gives the supplementary power metrics
  computed for lognormally distributed data. Defaults to `NULL`; i.e. no
  extra output.

- symbology:

  A character string "default" or a user-defined function that specifies
  a symbology typically used to characterise the patterns of change in
  and the status of each time series. Defaults to `NULL`; i.e. no
  symbology. Multiple symbologies can be applied. See section on
  symbologies for more details.

- symbology_control:

  A named list of control options for the symbology. See section on
  symbologies for more details.

- determinandGroups:

  Optional. A list with `labels` and `levels` that gives the determinand
  groups (as specified in the determinand reference table) more
  meaningful names for reporting purposes. The life of this argument is
  limited.

- timestamp:

  Logical. `FALSE` (the default) does nothing. `TRUE` outputs an extra
  column with the date and time that the summary file was created.

- append:

  Logical. `FALSE` (the default) overwrites any existing summary file.
  `TRUE` appends data to it, creating it if it does not yet exist.

## Value

A data frame (`export = FALSE`) or a csv file (`export = TRUE`)
summarising the assessment of each time series. The (compartment
specific) variables that are always present are described first. Other
variables related to regions, normalisation, thresholds, symbologies and
power are described later. For simplicity, the statistical metrics
assume the data are concentrations that are assessed on the log-scale.
Adjustments for other types of measurement are described later.

### Standard output

The following columns are always present

[TABLE]

### Regions

Regional variables are provided if they are supplied in the station
input file (and correctly picked up using the `control` argument of
`read_data`). The following columns appear by default for

|  |  |
|----|----|
| OSPAR assessments |  |
|  | `OSPAR_region` |
| [OSPAR region](https://odims.ospar.org/en/submissions/ospar_regions_2017_01/) where the monitoring station is located |  |
|  | `OSPAR_subregion` |
| [OSPAR MIME subregion](https://odims.ospar.org/en/submissions/ospar_assessment_areas_2017_05/) |  |
|  |  |
|  |  |
|  | HELCOM assessments |
|  |  |
| `HELCOM_subbasin` | HELCOM sub-basin where the monitoring station is located |
|  |  |
| `HELCOM_L3` | HELCOM L3 area |
|  |  |
| `HELCOM_L4` | HELCOM L4 area |
|  |  |
|  |  |
|  |  |
| AMAP assessments |  |
|  | `AMAP_arctic_lme` |
| AMAP Arctic large marine ecosystem where the monitoring station is located |  |

### Normalisation

Normalisation variables are provided if the data have been normalised
(e.g. adjusted to a specified sediment size fraction or lipid content)
using the `normalise` argument of `create_timeseries`. The variables are

|  |  |
|----|----|
| `normaliser` | The variable used to normalise concentrations. See the determinand reference table. The [ICES reference codes for PARAM](http://vocab.ices.dk/?ref=37) are often used. |
|  |  |
| `normaliser_value` | The value of the normaliser that concentrations have been normalised to. |
|  |  |
| `normaliser_unit` | The unit of `normaliser_value`. See the determinand reference table. The [ICES reference codes for MUNIT](https://vocab.ices.dk/?ref=155) are often used. |

### Thresholds

Four variables are provided for each threshold specified in argument
`AC` of
[run_assessment](http://osparcomm.github.io/HARSAT/reference/run_assessment.md).
(These thresholds must also be in the threshold reference table.)
Specifying the `"EQS"` threshold, for example, would produce the
following variables:

|  |  |
|----|----|
| `EQS_value` | The value of the threshold (EQS) in the same basis and units (and normalised in the same way) as the concentration data. |
|  |  |
| `EQS_diff` | The difference between `climit_last_year` and `EQS_value`. Negative values correspond to mean concentrations in the last monitoring year that were significantly (p \< 0.05) below the threshold (EQS). If a parametric model cannot be fitted, then an ad-hoc comparison is made by calculating the difference between `mean_last_year` and `EQS_value`; however, no statistical significance can be inferred from this. |
|  |  |
| `EQS_achieved` | The first year (moving forward) in which the mean concentration is predicted to be below the threshold (EQS). This is only calculated if a parametric model has been fitted. Four cases are considered. 1) If `mean_last_year` \\\le\\ EQS, then concentrations are already below the EQS and `EQS_achieved` is set to `last_year`. 2) If `mean_last_year` \> EQS and `recent_change` \< 0 then concentrations are predicted to decrease and `EQS_achieved` is set to the first year that the predicted concentration is below the EQS assuming the rate of decrease is given by `recent_change`; the year is truncated at 3000 to prevent meaningless values. 3) If `mean_last_year` \> EQS and `recent_change` \\\ge\\ 0 then concentrations are predicted to increase and the mean concentration will never be below the EQS so `EQS_achieved` is arbitrarily set to 3000. 4) If `mean_last_year` \> EQS and no trend is estimated then `EQS_achieved` is left blank. |
|  |  |
| `EQS_below` | The result of a non-parametric test of whether mean concentrations are below the threshold (EQS). This is a one-sided sign-test using the last five monitoring years. It provides a non-parametric alternative to the parametric test of status based on *cl_last_year* and is particularly useful when the data are dominated by censored measurements and a parametric model can't be fitted. |

When thresholds have been grouped (using argument `threshold_groups`), a
fifth variable is produced. For example, suppose "EAC" is the name of a
group which comprises thresholds "EAC", "ERL", "EQS" and "FEQG" (see
examples). Then the fifth variable would be

|  |  |
|----|----|
| `EAC_type` ` ` | The name of the threshold used (e.g. "EAC", "ERL", "EQS" or "FEQG") |

### Symbologies

Symbology variables are provided if the `symbology` argument is used.
The symbology variables can be many and varied (depending on the
user-specification) and the options available are fully described in the
main section on Symbologies further below. However, to illustrate, if
the default symbology is used (`symbology = "default"`) then there are
two symbology variables which will usually be

|          |                                                        |
|----------|--------------------------------------------------------|
| `shape`  | A 'shape' categorising the fitted trend.               |
|          |                                                        |
| `colour` | A 'colour' categorising the status of the time series. |

### Power

Power metrics are produced if `extra_output = "power"`. The power
metrics depend on three parameters which can be set using the `control`
argument of
[run_assessment](http://osparcomm.github.io/HARSAT/reference/run_assessment.md).
They are `target_power`, `target_trend` and `size` which have default
values of 90%, 5% and 5% respectively. The metrics are

|  |  |
|----|----|
| `power_dt_obs` | The percentage annual increase in concentration detectable with `target_power` by a two-sided test at the `size` significance level given the observed pattern of monitoring (i.e. same years and number of samples per year as the time series) |
|  |  |
| `power_dt_seq` | The percentage annual increase in concentration detectable with `target_power` by a two-sided test at the `size` significance level assuming that any gaps in the time series have also been monitored (i.e. sequential monitoring from `first_year_all` to `last_year`) |
|  |  |
| `power_dt_ten` | The percentage annual increase in concentration detectable with `target_power` by a two-sided test at the `size` significance level assuming ten years of sequential monitoring |
|  |  |
| `power_ny_seq` | The number of sequential years of monitoring required to detect a `target_trend` annual increase in concentration with `target_power` by a two-sided test at the `size` significance level |
|  |  |
| `power_pw_obs` | The power of detecting a `target_trend` annual increase in concentration using a two-sided test at the `size` significance level given the observed pattern of monitoring |
|  |  |
| `power_pw_seq` | The power of detecting a `target_trend` annual increase in concentration using a two-sided test at the `size` significance level assuming that any gaps in the time series have also been monitored |
|  |  |
| `power_pw_ten` | The power of detecting a `target_trend` annual increase in concentration using a two-sided test at the `size` significance level assuming ten years of sequential monitoring |

  

## Symbologies

### Default symbology

`symbology = "default"` calls a pre-defined symbology that generates a
'shape' and a 'colour' to characterise the trend and status of each time
series. Its behaviour is controlled using `symbology_control`, a named
list with the following elements:

- `shape`: a list with names `none`, `mean`, `flat`, `up`, `down` giving
  the shape associated with each pattern of change. Here, `none`
  corresponds to insufficient data to fit a parametric model; `mean` to
  sufficient data to fit a parametric model but not to assess for
  trends; `flat` to no significant change in level (concentration) over
  time; `up` to a \#' significant increase in level over time; `down` to
  a significant decrease in level over time. Their default values are
  `"small_open_circle"`, `"small_filled_circle"`,
  `"large_filled_circle"`, `"upward_triangle"`, `"downward_triangle"`

- `alpha` is the size of the test for change; default = `0.05`

- `change` determines whether the change is based on the recent time
  window (typically the last twenty years) or the whole time series;
  options `"recent"` (default) and `"overall"`

- `colour` (default `NULL`) is a named list that characterises the
  status of a time series based on specified thresholds. The list names
  must match (a subset of) the names of the thresholds used in the
  assessment or, if the thresholds have been grouped, the group names.
  Each threshold must have two elements: `below` gives the colour if the
  time series is significantly below the threshold (p \< 0.05); `above`
  gives the colour otherwise. If multiple thresholds are used, they must
  be ordered from best to worst status. See examples

- `no_threshold` (default `"black"`) is the colour used when no
  thresholds are applied to a time series. Another option might be to
  use `NA_character_`

- `adjust_nonparam` (default `TRUE`) is a logical that allows the
  symbology to be adjusted for short time series (often dominated by
  less-than values) where a non-parametric test for status can be
  applied

- `names` (default `list(colour = "colour", shape = "shape")`) allows
  the names of the symbology columns in the summary table to be
  adjusted; this can be important if multiple symbologies are applied

### Custom symbologies:

Users can apply custom symbologies by letting `symbology` be a
user-supplied function of the form `fn(summary, info, control)` where:

- `summary` is the summary table before applying the symbology; for
  convenience, there is an additional column `method` which doesn't
  appear in the final summary table but takes, in particular, values
  `"none"` and `"mean"` corresponding respectively to no parametric
  model and insufficient data to fit a trend (see `shape` above)

- `info` contains the contents of `harsat_obj$info`; i.e. all the
  reference tables and additional information about the assessment. For
  convenience, it also contains a temporary element `.threshold_group`
  which has the names of the threshold groups (which can differ from the
  thresholds themselves)

- `control` contains `symbology_control` and allows the user to pass
  additional information to the function

The output of the function must be a data frame with one column called
`series` that contains the series identifier of each time series (not
necessarily in the same order as the summary table) and symbology
columns, but they must not share any of the existing names in the
summary table.

See the examples for more inspiration.

### Multiple symbologies:

Multiple symbologies can be applied by specifying a named list whch can
be a mixture of default symbologies and custom symbologies.
`symbology_control` must then be a named list (with the same names)
giving control information for each symbology. It is important to ensure
that each symbology gives output columns with different names. See
examples.  

## Examples

``` r

# Default symbology with one threshold: the EQS. The colour will be "green"
# if the time series is significantly below the EQS in the last monitoring
# year and "red" otherwise 
if (FALSE) { # \dontrun{
write_summary_table(
  water_assessment,
  symbology = "default",
  symbology_control = list(
    colour = list(EQS = list(below = "green", above = "red"))
  )
)
} # }

# Now applied using the overall change instead of the recent change.
if (FALSE) { # \dontrun{
write_summary_table(
  water_assessment,
  symbology = "default",
  symbology_control = list(
    colour = list(EQS = list(below = "green", above = "red")),
    change = "overall"
  )
)
} # }

# If we only want to change one shape, then we only need to specify that one
if (FALSE) { # \dontrun{
write_summary_table(
  water_assessment,
  symbology = "default",
  symbology_control = list(
    colour = list(EQS = list(below = "green", above = "red")),
    shape = list(flat = "square")
  )
)
} # }

# Assessment thresholds grouped into BAC and EAC equivalents.
# Symbology now has two thresholds giving:
# "blue" if significantly below the BAC
# "orange" if not significantly below the BAC and there is no EAC
# "green" if significantly below the EAC but not the BAC
# "red" otherwise  
if (FALSE) { # \dontrun{
write_summary_table(
  sediment_assessment,
  threshold_groups = list(
    BAC = "BAC", 
    EAC = c("EAC", "ERL", "EQS", "FEQG")
  ),
  symbology = "default", 
  symbology_control = list(
    colour = list(
      BAC = list(below = "blue", above = "orange"),
      EAC = list(below = "green", above = "red")
    ), 
  )
)
} # }

# Assessment thresholds grouped into BAC and EAC equivalents. Human health
# thresholds grouped as HQS
# Two symbologies applied, one for environmental thresholds, the other for
# health thresholds
# Note the named lists and that the output names are specified 
if (FALSE) { # \dontrun{
write_summary_table(
  biota_assessment,
  threshold_groups = list(
    BAC = c("BAC", "NRC"),
    EAC = c("EAC", "FEQG", "LRC", "QSsp"), 
    HQS = c("MPC", "QShh")
  ),
  symbology = list(env = "default", health = "default"), 
  symbology_control = list(
    env = list(
      colour = list(
        BAC = list(below = "blue", above = "orange"),
        EAC = list(below = "green", above = "red")
      ), 
      names = list(shape = "shape_env", colour = "colour_env")
    ),
    health = list(
      colour = list(HQS = list(below = "green", above = "red")), 
      names = list(shape = "shape_health", colour = "colour_health")
    )
  )
)
} # }

# Custom symbology that only reports time series where there is sufficient
# information to assess trends and which colours the time series by whether, 
# for each determinand, mean concentrations in the last monitoring year are 
# below or above the median concentration observed across time series 
if (FALSE) { # \dontrun{
symbology_user <- function(summary, info, control) {
  summary <- dplyr::mutate(
    summary,
    shape = dplyr::case_when(
      is.na(p_overall_change)   ~ NA_character_,
      p_overall_change > 0.05   ~ "circle",
      overall_change > 0        ~ "upward_triangle",
      overall_change < 0        ~ "downward_triangle"
    )
  )
  summary <- summary |> 
    dplyr::group_by(determinand) |>
    dplyr::mutate(
      .shape = !is.na(shape),
      colour = dplyr::case_when(
        !.shape                                          ~ NA_character_,
        mean_last_year <= median(mean_last_year[.shape]) ~ "blue",
       mean_last_year > median(mean_last_year[.shape])  ~ "red"
      )
    ) |>
    dplyr::ungroup()
  summary[c("series", "shape", "colour")]
}

write_summary_table(
  biota_assessment,
  symbology = symbology_user
)
} # }

```
