---
title: "CBM_dataPrep"
subtitle: "v.1.0.0.9000"
date: "Last updated: 2026-12-02"
output:
  html_document:
    keep_md: yes
editor_options:
  chunk_output_type: console
  markdown: 
    wrap: sentence
---

# CBM_dataPrep

:::{.rmdimportant}
This documentation is a work in progress. Potential discrepancies and omissions may exist for the time being. If you find any, please contact us [here](https://github.com/PredictiveEcology/CBM_dataPrep/issues).
:::

### Authors

- Céline Boisvenue <celine.boisvenue@nrcan-rncan.gc.ca> [aut, cre]
- Susan Murray <murray.e.susan@gmail.com> [ctb]

## Overview
[CBM_dataPrep](https://github.com/PredictiveEcology/CBM_dataPrep.git) processes spatially explicit inputs for use in [CBM_vol2biomass](https://github.com/PredictiveEcology/CBM_vol2biomass.git) and [CBM_core](https://github.com/PredictiveEcology/CBM_core.git). In *SpaDES-speak*, it has two events, the `init` event (scheduled once) and the `readDisturbanceEvents` which processes disturbances (usually provided as rasters) into a table format used in [CBM_core](https://github.com/PredictiveEcology/CBM_core.git). [SpaDES](https://SpaDES.PredictiveEcology.org) was designed for spatially explicit modelling and provides a wide variety of tools to support it. [CBM_dataPrep](https://github.com/PredictiveEcology/CBM_dataPrep.git) makes use of these tools. We use an example that simulates a scenario where remotely-sensed disturbances are simulated in the managed forests of Saskatchewan from 1985 to 2011, as described in @boisvenue2016 (scenario = time horizon + disturbances).

## Background
The default structure of [SpaDES](https://SpaDES.PredictiveEcology.org) modules has the [`.inputObjects`](https://predictiveecology.github.io/spadesCBM/lexicon.html#inputobjects) function, and in this function in [CBM_dataPrep](https://github.com/PredictiveEcology/CBM_dataPrep.git), we make use of the [`reproducible::prepInputs`](https://predictiveecology.org/training/_book/prepInputs.html) function, an important part of the [SpaDES](https://SpaDES.PredictiveEcology.org) toolkit (see the [SpaDES training manual](https://predictiveecology.org/training/_book/) for more details), enabling repeatable continuous workflows.

This module reads in various spatially explicit Canada-wide rasters that are processed and cropped to our study area defining `masterRaster`. The characteristics (projection, resolution, etc.) of this [`masterRaster`](https://predictiveecology.github.io/spadesCBM/lexicon.html#masterRaster) are transferred to other rasters used in the simulation via the function [`reproducible::prepInputs`](https://predictiveecology.org/training/_book/prepInputs.html). All rasters are matched to the [`masterRaster`](https://predictiveecology.github.io/spadesCBM/lexicon.html#masterRaster) using the [`reproducible::prepInputs`](https://predictiveecology.org/training/_book/prepInputs.html) function. 

## Inputs

<table class="table" style="color: black; margin-left: auto; margin-right: auto;">
<caption>List of module input objects and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> Name </th>
   <th style="text-align:left;"> Class </th>
   <th style="text-align:left;"> Description </th>
   <th style="text-align:left;"> Source </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> masterRaster </td>
   <td style="text-align:left;"> SpatRaster or character </td>
   <td style="text-align:left;"> Raster template defining the study area. NA cells will be excluded from analysis. This can be provided as a SpatRaster or URL. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> adminLocator </td>
   <td style="text-align:left;"> sf, SpatRaster, sourceID, URL, or character </td>
   <td style="text-align:left;"> Canada administrative boundary name(s). This can be provided as a spatial object, a `CBMutils::CBMsources` sourceID, a URL, or a single value for all cohorts. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> ecoLocator </td>
   <td style="text-align:left;"> sf, SpatRaster, sourceID, URL, or numeric </td>
   <td style="text-align:left;"> Canada ecozone ID(s). This can be provided as a spatial object, a `CBMutils::CBMsources` sourceID, a URL, or a single value for all cohorts. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageLocator </td>
   <td style="text-align:left;"> sf, SpatRaster, sourceID, URL, or numeric </td>
   <td style="text-align:left;"> Cohort ages at the simulation start year. This can be provided as a spatial object, a `CBMutils::CBMsources` sourceID, a URL, or a single value for all cohorts. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageDataYear </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> Year that the ages in `ageLocator` represent. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageBacktrackSplit </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Optional. If backtracking ages, split the age layer by these `cohortDT` or `gcMeta` columns when interpolating ages. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageSpinupMin </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> Minimum age for cohorts during spinup. Temporary fix to CBM_core issue #1: https://github.com/PredictiveEcology/CBM_core/issues/1 </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> gcIndexLocator </td>
   <td style="text-align:left;"> sf, SpatRaster, or character </td>
   <td style="text-align:left;"> Growth curve ID(s). This can be provided as a spatial object, a URL, or a single value for all cohorts. If provided, IDs will be added to the 'curveID' column of `cohortDT` and `curveID` will be set to 'curveID' </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> cohortLocators </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Named list of data sources defining cohorts. Each item may be a spatial object, a `CBMutils::CBMsources` sourceID, a URL, or a single value for all cohorts. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> CBMsourceIDs </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> `CBMutils::CBMsources` sourceID(s) to use as cohort locators. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> curveID </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Column(s) uniquely defining each growth curve in `cohortDT` and `userGcMeta`. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> userGcMeta </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Growth curve metadata. An input to CBM_vol2biomass. If provided, species names or LandR codes will be matched with known species get additional attributes. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> gcMeta </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Growth curve metadata. An input to CBM_core. If provided, species names or LandR codes will be matched with known species get additional attributes. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> disturbanceMeta </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table defining disturbance event types </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> disturbanceRasters </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Set of spatial data sources containing locations of disturbance events for each year. List items must be named by disturbance event IDs found in `disturbanceMeta`. Within each event's list, items must be named by the 4 digit year the disturbances occured in. For example, event type 1 disturbance locations for 2025 can be accessed with `disturbanceRasters[["1"]][["2025"]]`. Each disturbance item can be one of the following: a terra SpatRaster layer, one or more raster file paths, or sf polygons. All non-NA areas will be considered events unless the 'sourceValue' column is set. </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
  <tr>
   <td style="text-align:left;"> disturbanceSource </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Names of known disturbance sources to use. Can be one or more of: 'NTEMS'. NTEMS source: CA Forest Fires 1985-2020 and CA Forest Harvest 1985-2020 GeoTIFF layers. Hermosilla, T., M.A. Wulder, J.C. White, N.C. Coops, G.W. Hobart, L.B. Campbell, 2016. Mass data processing of time series Landsat imagery: pixels to data products for forest monitoring. International Journal of Digital Earth 9(11), 1035-1054 (Hermosilla et al. 2016). </td>
   <td style="text-align:left;">
<a href="NA">  </a>
</td>
  </tr>
</tbody>
</table>

### Parameters

<table class="table" style="color: black; margin-left: auto; margin-right: auto;">
<caption>List of module parameters and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> Name </th>
   <th style="text-align:left;"> Class </th>
   <th style="text-align:left;"> Default </th>
   <th style="text-align:left;"> Range </th>
   <th style="text-align:left;"> Description </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> saveRasters </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> Save rasters of inputs aligned to the `masterRaster` </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageBacktrack </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> Age backtracking parameters </td>
  </tr>
  <tr>
   <td style="text-align:left;"> parallel.cores </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> Number of cores to use in parallel processing </td>
  </tr>
  <tr>
   <td style="text-align:left;"> parallel.chunkSize </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 25000 </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> Chunk size to use in parallel processing </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .useCache </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> init </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> Cache module events </td>
  </tr>
</tbody>
</table>

## Module functioning
[CBM_dataPrep](https://github.com/PredictiveEcology/CBM_dataPrep.git) has 3 events; `prepCohorts`, `prepVol2Biomass`, and `MatchSpecies`, which are run only once, and the `readDisturbances` event, which is repeated for each simulation year.

### `prepCohorts`
This event reads in the study area's spatial inputs from [CBM_dataPrep_SK](https://github.com/PredictiveEcology/CBM_dataPrep_SK.git) and processes them into two tables, `cohortDT` and `standDT` to be used in [CBM_core](https://github.com/PredictiveEcology/CBM_core). 

### `prepVol2Biomass`
This short event defines the unique growth curves that will be used int he [CBM_vol2Biomass](https://github.com/PredictiveEcology/CBM_vol2Biomass) module based on [spatial units](https://predictiveecology.github.io/spadesCBM/lexicon.html#ecozone-vs-spatial-unit).

### `MatchSpecies`
Here the module matches species in user provided data tables to get additional attributes. 

### `readDisturbances`
This event serves to process disturbance events for each simulation year. Separating this processing from the other events enables dynamic linkages to disturbance models. However, in our example, disturbances are provided in the form of remotely-sensed disturbance rasters. This is the only event in this module that is run more than once. 

### Disturbances
There are 468 unique disturbance matrices identified in the defaults. Since root parameters and snag carbon transfer rates have hardwood and softwood specific rates, each disturbance has a hardwood and a softwood instance, which means we have 234 unique disturbances across Canada as defaults in this modelling system, one for hardwood and one for softwood. A user could add or modify the proportions transferred between pools to represent a disturbance. 

*Figure 1: Proportional carbon transfers between pools during a fire in Saskatchewan*

![](https://raw.githubusercontent.com/PredictiveEcology/spadesCBM/main/manual/images/WildfireAlluvial.png){fig-align="center" width="600"}

There are a series of helper functions in [CBMutils](https://github.com/PredictiveEcology/CBMutils.git) to help users explore and navigate disturbance matrices: 
- [spuDist()](https://github.com/PredictiveEcology/CBMutils/blob/999be36d3e1cccbd3a2156f671b3ed680e5cf8c8/R/CBM-CFS3_DB-ListDisturbances.R#L271) for extracting the disturbances in a specific spatial unit,
- [simDist()](https://github.com/PredictiveEcology/CBMutils/blob/999be36d3e1cccbd3a2156f671b3ed680e5cf8c8/R/CBM-CFS3_DB-ListDisturbances.R#L449) which lists the disturbances used in a simulation, and
- [seeDist()](https://github.com/PredictiveEcology/CBMutils/blob/999be36d3e1cccbd3a2156f671b3ed680e5cf8c8/R/CBM-CFS3_DB-ListDisturbances.R#L384) which pulls out the proportions from source to sink pools.

Because growth curves can be identified by strata, multiple columns can be used to identify growth curves using the `curveID` object. In our example, only **gcids** is used.

## Outputs

<table class="table" style="color: black; margin-left: auto; margin-right: auto;">
<caption>List of module output objects and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> Name </th>
   <th style="text-align:left;"> Class </th>
   <th style="text-align:left;"> Description </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> standDT </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table of stand attributes. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> cohortDT </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table of cohort attributes. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageDataYear </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> Year that the ages in `ageLocator` represent. If `ageLocator` is a `CBMutils::CBMsources` sourceID this will be automatically set. Otherwise, if omitted, ages are assumed to represent the simulation start year. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> curveID </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Column(s) uniquely defining each growth curve in `cohortDT` and `userGcMeta`. Defaults to the nmes of the columns created by `cohortLocators` and `CBMsourceIDs`. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> userGcLocations </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table of combinations of growth curve, admin location, and ecozone ID in `cohortDT`. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> userGcMeta </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Growth curve metadata with additional species attributes. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> gcMeta </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Growth curve metadata with additional species attributes. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> disturbanceMeta </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table defining `disturbanceEvents` event types. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> disturbanceEvents </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table of disturbance events. </td>
  </tr>
</tbody>
</table>


## Links to other modules

- [CBM_defaults](https://github.com/PredictiveEcology/CBM_defaults)
- [CBM_vol2biomass](https://github.com/PredictiveEcology/CBM_vol2biomass)
- [CBM_dataPrep_SK](https://github.com/PredictiveEcology/CBM_dataPrep_SK)
- [CBM_core](https://github.com/PredictiveEcology/CBM_core)
