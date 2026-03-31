In teleseismic tomography, relative traveltime differences should not be hugely different for stations that are close by. Such spatial dissimilarity can be quantified by the misfit of the "observed" traveltime to a smoothed, fitted surface (field) representing traveltime values across the 2D map domain.

This code identifies and removes outlier picks (relative traveltimes at each station) on the basis of the overall spatial distribution of picks. (Re)removal of the traveltime mean for each ttr file can be requested with the `rm_mean` option in `config.yml`. Plots of the filtering process can be requested using the `make_plots` variable in `config.yml` (currently true/on). Written for the processing of teleseismic relative traveltime picks in .ttr tab-separated format. Note: this method is not suitable for identifying anomalous picks near the margins of the network of stations (i.e., stations close to the convex hull of the station set).

The folder containing all the input/unfiltered .ttr files is specified by the `tele_dir` variable in `config.yml`.

After running `spatial_outliers.py`, the following are output:
- Into the folder specified by the `dest_dir` variable in `config.yml`:
    - Filtered pick files (.ttr files)
    - Plots if requested (.pdf files)
- Into this directory:
    - Removed data/metadata in `removed_picks.json` in the format: "event":\["removed pick"\] where the removed pick has the format "line_\<line\>_\<pick data\>"

The file structure structure and `config.yml` contents is currently configured to run an example for the event file `./ttrs/1.P.ttr`.
