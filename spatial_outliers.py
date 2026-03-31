#!/usr/bin/env python3

'''
Relative Traveltime Spatial Outlier Identifier | Identify relative traveltime values that are likely to be anomalous in the context of the surrounding spatial distribution of relative traveltime values.
    Copyright (C) 2025 Yingbo Li

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
'''

import os
from io import StringIO
import subprocess
import shutil
from scipy.interpolate import RBFInterpolator
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import json
from tqdm import tqdm

import yaml

# Load configuration file.
with open("config.yml") as infile:
    config = yaml.safe_load(infile)["spatial_outliers"]
# Alias configuration categories.
strength_controls = config["strength"]
dirs = config["directories"]
options = config["options"]
# Alias configuration options.
critical_misfit = strength_controls["critical_misfit"]
smoothing = strength_controls["smoothing"]
tele_dir = dirs["tele_dir"]
dest_dir = dirs["dest_dir"]
plots_dir = dirs["plots_dir"]
rm_mean = options["rm_mean"]
make_plots = options["make_plots"]
min_picks = options["min_picks"]
min_lat = options["min_lat"]
max_lat = options["max_lat"]
min_lon = options["min_lon"]
max_lon = options["max_lon"]


# Create output directories if they don't already exist.
for d in [dest_dir,plots_dir]:
    if not os.path.exists(d):
        os.mkdir(d)
# Identify input teleseismic traveltime (.ttr) files.
fs = [f for f in os.listdir(tele_dir) if f.endswith(".ttr")]

# Intiatialize variables for recording and reporting on pick rejections.
total_rm = 0
total = 0
rm = dict()
# Iterate through the ttr files.
for f in tqdm(fs):
    tele = os.path.join(tele_dir,f)
    # Identify the number of total picks specified by the current ttr file from the header (in case there are inactive picks in the ttr file).
    with open(tele) as infile:
        n_picks = int(infile.read().split("\n")[0].strip())
    # Parse FMTOMO format ttr file into dataframe.
    df = pd.read_csv(tele,skiprows=3,names=["lat","lon","depth","tt","u_tt"],sep=r"\t",engine="python")
    # Take only the active picks for further analysis (i.e., those that are specified by the ttr file's header).
    df = df.iloc[:n_picks]
    # Ensure a depth exists for all stations (picks).
    df.loc[df["depth"].isna(),"depth"] = 0
    # Apply station location filter if requested
    if min_lon:
        df = df[df["lon"]>=min_lon]
    if max_lon:
        df = df[df["lon"]<=max_lon]
    if min_lat:
        df = df[df["lat"]>=min_lat]
    if max_lat:
        df = df[df["lat"]<=max_lat]
    # Only consider ttr files that contain at the least critical number of picks as a minimum after the station location filter is applied.
    if len(df)>=min_picks:
        # Extract and convert necessary parameters from the dataframe.
        xy = df[["lon","lat"]].to_numpy() # locations
        tt = df["tt"].to_numpy() # traveltimes
        # Create an RBF interpolator for traveltime given location.
        interpolator = RBFInterpolator(xy,tt,kernel="thin_plate_spline",smoothing=smoothing)
        # Define the number of points (50 x 50) on an interpolation grid purely for visualization purposes (this isn't used to identify anomalous traveltimes).
        n_x = 50
        n_y = n_x
        # Pad the map extent purely for visualization.
        pad_x = 0.2 * (max(df["lon"]) - min(df["lon"]))
        pad_y = 0.2 * (max(df["lat"]) - min(df["lat"]))
        # Construct x,y arrays covering the map extent.
        xs = np.linspace(min(df["lon"])-pad_x,max(df["lon"])+pad_x)
        ys = np.linspace(min(df["lat"])-pad_y,max(df["lat"])+pad_y)
        # Convert x,y arrays to an array of coordinates.
        grid_x,grid_y = np.meshgrid(xs,ys)
        grid_xy = np.array([grid_x.flatten(),grid_y.flatten()]).T
        # Evaluate the RBF interpolator throughout the map extent.
        tt_interp = interpolator(grid_xy)
        grid_tt = tt_interp.reshape(n_x,n_y)
        # Evaluate the RBF interpolator at all station locations.
        sampler_xy = xy
        predicted_tt = interpolator(sampler_xy)
        # Compute the misfit between the observed traveltime and traveltime predicted by the interpolator at each station.
        delta_tt = abs(tt - predicted_tt)
        # Initialize list to store the indices of rejected picks.
        reject_idxs = []
        # Iterate through the pick misfits.
        for i in range(len(delta_tt)):
            if delta_tt[i]>critical_misfit:
                reject_idxs.append(i)
        # Add to the accounting variables.
        total_rm += len(reject_idxs) # number removed
        total += len(tt) # number total (after station location filtering)
        # Load pick lines from ttrs into list (and set a depth of zero where not provided).
        with open(tele) as infile:
            lines = infile.read().replace("\t\t","\t0\t").split("\n")
        # Isolate the ttr header.
        header = lines[:3]
        ## THIS MIGHT BE REDUNANT: ##
        # Format the picks.
        tmp_str = StringIO()
        if rm_mean:
            df["tt"] = df["tt"]-df["tt"].mean()
        df.to_csv(tmp_str,header=None,index=None,sep="\t")
        tmp_str.seek(0)
        # Split the picks into lines.
        picks = tmp_str.read().split("\n")
        tmp_str.close()
        ## ... ##
        # Identify the picks that are accepted.
        accepted_picks = [p for i,p in enumerate(picks) if (i not in reject_idxs) and (p.strip())]
        # Identify the picks that are rejected.
        rm[f] = ["line_%u_" % i + p for i,p in enumerate(picks) if (i in reject_idxs) and (p.strip())]
        # Set the number of accepted picks in the ttr header.
        header[0] = str(len(accepted_picks))
        # Save the filtered ttr file.
        with open(os.path.join(dest_dir,f),"w") as outfile:
            outfile.write("\n".join(header+accepted_picks))
        # Generate a plot if requested.
        if make_plots:
            # Identify the extrema of traveltimes (both observed and interpolated to ensure a common colormap for the two).
            max_tt = max(max(tt),max(predicted_tt))
            min_tt = min(min(tt),min(predicted_tt))
            # Make the extrema symmetrical.
            if abs(min_tt) > abs(max_tt):
                max_tt = -min_tt
            else:
                min_tt = -max_tt
            # Identify the range of traveltimes.
            tt_range = max_tt - min_tt
            # Generate a colormap to cover the entire traveltime range.
            the_cmap = mpl.colormaps["seismic"]
            cmap = lambda x : the_cmap(int((x - min_tt)/tt_range * 255))
            # Initialize plot (two subplots in a row).
            fig,axs = plt.subplots(1,2,sharey=True,constrained_layout=True,figsize=(8,5))
            # Move to plot on right.
            ax = axs[1]
            # Plot the interpolation field.
            mesh_plot = ax.pcolormesh(xs,ys,grid_tt,vmin=min_tt,vmax=max_tt,cmap=the_cmap)
            # Plot the interpolation at stations and misfit at stations.
            # Compute the absolute traveltime misfit between observed and interpolated.
            delta_tt = abs(tt - predicted_tt)
            # Identify the extrema of absolute misfits.
            min_delta_tt = min(delta_tt)
            max_delta_tt = max(delta_tt)
            # Plot the stations with rejected picks (extreme misfits) as stars.
            for i in range(len(delta_tt)):
                if delta_tt[i]>critical_misfit:
                    ax.scatter(*sampler_xy[i],c="white",edgecolors="k",s=150,marker="*")
            # Plot the stations shaded by their misfit.
            delta_plot = ax.scatter(*sampler_xy.T,c=delta_tt,cmap=mpl.colormaps["viridis_r"],vmin=min_delta_tt,vmax=max_delta_tt,edgecolors="k",s=20)
            ax.set_title("Predicted and abs(misfit)")
            ax.set_aspect("equal")
            # Move to plot on left.
            ax = axs[0]
            # Plot stations shaded by their observed traveltime.
            tt_scatter = ax.scatter(*xy.T,c=tt,vmin=min_tt,vmax=max_tt,cmap=the_cmap,edgecolors="k",s=50)
            # Plot admin.
            ax.set_title("Observed")
            ax.set_aspect("equal")
            ax.set_ylim(min(ys),max(ys))
            ax.set_xlim(min(xs),max(xs))
            fig.suptitle(f + " Crit msft: %s" % critical_misfit)
            plt.colorbar(delta_plot,label="abs(misfit) /s",ax=axs[1])
            plt.colorbar(tt_scatter,label="tt /s",ax=axs[1])
            plt.savefig(os.path.join(plots_dir,f + ".pdf"))
            plt.close("all")
# Print stats.
print("")
print(total_rm,"pick(s) removed out of an unfiltered total of",total)
# Save the removed picks.
with open("removed_picks.json","w") as outfile:
    json.dump(rm,outfile,indent=2)
