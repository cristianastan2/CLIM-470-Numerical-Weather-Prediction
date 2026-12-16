
import os
import numpy as np
from array import array
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MultipleLocator, MaxNLocator
from scipy.constants import gravitational_constant

def plot_topo(z_bin, grid_cell_size):
    # plot one time

    # zc = ax.contour(z_bin[:,:])
    # ax.set_title('project surface topography')

    x = np.arange(0,6010, grid_cell_size)
    y = np.arange(0,2010, grid_cell_size)
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)

    cmap = LinearSegmentedColormap.from_list('topo', ['lightblue', 'blue', 'green', 'yellow'])
    zc = ax.contourf(x, y, z_bin, cmap=cmap)
    # zc = ax.contourf(x,y,z_bin[:,:], cmap='terrain')
    ax.set_title('project topography', pad=22)
    ax.text(0.5, 1.02, "Gary Greenwood (CLIM470)", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=10, color="gray")
    ax.text(0.5, -0.5, "showing topography generated with cell-size: "+ str(grid_cell_size),
            transform=ax.transAxes, ha="center", va="bottom", fontsize=10, color="black")
    fig.colorbar(zc, ax=ax, label='elevation')
    ax.set_aspect('equal')
    ax.grid(True, color='black', alpha=0.4, linestyle='--', linewidth=0.5)
    ax.set_ylabel("km in y direction (latitude)", color="red")
    ax.set_xlabel("km in x direction (longitude)", color="red")

    fig.savefig("./firsttopo" + str(grid_cell_size) + ".png", bbox_inches="tight")
    plt.clf()   # clear current figure
    plt.cla()   # clear current axes
    plt.close(fig)
    return (1)

def plot_section(z_bin, grid_cell_size):
    x = np.arange(0,6010, grid_cell_size)
    z = z_bin[0, :]
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)
    ax.plot(x, z, color='blue', linewidth=2, label='topo section')

    ax.set_title('Project Topography - Section', pad=22)
    ax.text(0.5, 1.02, "Gary Greenwood (CLIM470)", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=10, color="gray")
    ax.text(0.5, -0.5, "showing topo section generated with cell-size " + str(grid_cell_size),
            transform=ax.transAxes, ha="center", va="bottom", fontsize=10, color="black")
    # fig.colorbar(zc, ax=ax, label='elevation')
    ax.set_aspect('equal')
    ax.grid(True, color='black', alpha=0.4, linestyle='--', linewidth=0.5)
    ax.set_ylabel("z height in meters", color="red")
    ax.set_xlabel("km in x direction (longitude)", color="red")

    fig.savefig("./firsttoposection" + str(grid_cell_size) + ".png", bbox_inches="tight")
    plt.clf()   # clear current figure
    plt.cla()   # clear current axes
    plt.close(fig)

def plot_grid(z_bin, H, U, V, grid_cell_size, stepname, username, contour_interval=None):
    # this plot will layer windbarbs and height contours on top of a basic grid
    # contour_interval = spacing between contour lines, in meters.
    #   None (the default) = pick a "nice" spacing automatically from the data
    #   25, 50, ...        = use exactly that spacing
    x = np.arange(0,6010, grid_cell_size)
    y = np.arange(0,2010, grid_cell_size)
    fig, ax = plt.subplots(figsize=(8, 5), dpi=150)

    cmap = LinearSegmentedColormap.from_list('topo', ['lightblue', 'blue', 'green', 'yellow'])
    # zc = ax.contourf(x, y, z_bin, cmap=cmap)
    # zc = ax.contourf(x,y,z_bin[:,:], cmap='terrain')

    # need to add a contour line for height.  formula is h + hs -H0.  H) is free water surface height
    # h is depth of fluid column.  hs is height of surface (topo)

    # this is original barbs line.  will try the one below for sparsing...
    # ax.barbs(x, y, U, V, length=5.5, linewidth=0.5, barbcolor = 'b', flagcolor = 'b')

    # how many grid points to skip between barbs:
    # 1 = every point, 2 = every other point, etc.
    # only thin the 125 grid, leave 250 and 500 alone
    if grid_cell_size == 125:
        skip = 2
    else:
        skip = 1

    # x[::skip]     -> every 'skip'-th x position
    # y[::skip]     -> every 'skip'-th y position
    # U[::skip, ::skip] -> every 'skip'-th row AND every 'skip'-th column
    # (U is [row, col] = [y, x], so the two slices must match x and y)
    ax.barbs(x[::skip], y[::skip], U[::skip, ::skip], V[::skip, ::skip],
             length=5.5, linewidth=0.5, barbcolor='b', flagcolor='b')


    # ---- height contour on its own right-hand y-axis ----
    # ---- contours of the water-surface deviation ----
    hzero = 5000                    # reference depth in meters (HZERO = 5 km)

    # x and y were built from grid_cell_size at the top of this function,
    # so z_bin must have one row per y value and one column per x value.
    if z_bin.shape != (len(y), len(x)):
        raise ValueError(f"z_bin has shape {z_bin.shape}, but grid_cell_size="
                         f"{grid_cell_size} implies {(len(y), len(x))}")

    dev = (z_bin + H) - hzero       # surface height minus reference, cell by cell (m)

    # The last row (y = 2000, the north wall) is never filled in by the model,
    # so leave it out. Warn if it isn't all zeros, so we never silently drop real data.
    if not np.all(dev[-1, :] == 0):
        print("note: last row of dev is not all zeros; check that dropping it is right")
    dev_good = dev[:-1, :]          # [:-1] means "every row except the last one"
    y_good = y[:-1]                 # matching y positions

    # Choose the contour levels (the values where lines are drawn)
    if contour_interval is None:
        # Automatic: MaxNLocator is matplotlib's tick-picker. tick_values(lo, hi)
        # returns evenly spaced "nice" numbers (steps like 25, 50, 100) covering the
        # data range, with at most about nbins intervals.
        levels = MaxNLocator(nbins=10, steps=[1, 2, 2.5, 5, 10]).tick_values(
            dev_good.min(), dev_good.max())
    else:
        # Fixed spacing: round the data range outward to multiples of the interval
        lo = np.floor(dev_good.min() / contour_interval) * contour_interval
        hi = np.ceil(dev_good.max() / contour_interval) * contour_interval
        levels = np.arange(lo, hi + contour_interval, contour_interval)

    cs = ax.contour(x, y_good, dev_good, levels=levels,
                    colors='black', linestyles='dashed', linewidths=1.0)

    # ---- labels: every other line, ONE label per line, near x = label_x ----
    label_x = 5500                  # km; move this if a label lands on a barb
    spots = []                      # the (x, y) positions where labels will go
    for i in range(0, len(cs.levels), 2):          # every 2nd level
        best = None
        for seg in cs.allsegs[i]:                  # a level may have several separate pieces
            if len(seg) == 0:
                continue
            k = np.argmin(np.abs(seg[:, 0] - label_x))   # vertex whose x is closest to label_x
            gap = abs(seg[k, 0] - label_x)
            if best is None or gap < best[0]:
                best = (gap, seg[k, 0], seg[k, 1])
        if best is not None:
            spots.append((best[1], best[2]))
    if spots:                       # skip if there are no lines to label
        ax.clabel(cs, manual=spots,
                  inline=True, fontsize=7, fmt='%g')   # inline=True breaks the line for the label


    ax.set_title('CLIM470 Project, winds and topography', pad=22)
    ax.text(0.5, 1.02, "data by Mel, Nate & Lorenzo, plotting by Gary",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=10, color="gray")
    ax.text(0.5, -0.4, f"{str(grid_cell_size)}-km resolution -- "
                       f"{stepname} - windbarbs (based on u,v, in knots)\n"  
                       f"\nheight contours - water surface devation - dashed lines",
            transform=ax.transAxes, ha="center", va="top", fontsize=9, color="black")
    #ax.text(0.5, -0.57, f"horizontal contours - green for bottom surface and cayenne for"
    #                   f" water column depth",
    #        transform=ax.transAxes, ha="center", va="bottom", fontsize=9, color="black")

    # fig.colorbar(zc, ax=ax, label='elevation')
    # ax.set_aspect('equal')
    # Fix the main axes limits explicitly so matplotlib can't change them
    ax.set_xlim(0, 6000)
    ax.set_ylim(-100, 2100)
    ax.set_yticks(np.arange(0, 2001, 500))

    # Instead of ax.set_aspect('equal'), set the box shape directly.
    # The box height/width ratio is 2000/6000, which gives the same
    # equal-scale look, and it works fine with twinx
    ax.set_box_aspect(2000 / 6000)
    # ax.grid(True, color='black', alpha=0.4, linestyle='--', linewidth=0.5)
    ax.set_ylabel("km in y direction (latitude)", color="red")
    ax.set_xlabel("km in x direction (longitude)", color="red")

    ax.xaxis.set_major_locator(MultipleLocator(1000))
    ax.xaxis.set_minor_locator(MultipleLocator(250))
    ax.yaxis.set_major_locator(MultipleLocator(500))
    ax.yaxis.set_minor_locator(MultipleLocator(125))
    ax.grid(True, which='major', color='black', alpha=0.4, linestyle='--', linewidth=0.8)
    ax.grid(True, which='minor', color='black', alpha=0.2, linestyle=':', linewidth=0.6)

    fig.savefig(f"./{username}_plot_" + str(grid_cell_size) + ".png", bbox_inches="tight")
    plt.clf()   # clear current figure
    plt.cla()   # clear current axes
    plt.close(fig)
    return (1)

import glob   # finds files whose names match a wildcard pattern, like ls MK_Hs_500_*
import os     # used here to read each file's modification time

def latest_csv_file(prefix):
    # this def is modeled on latest_file(), but for simpler csv fil
    pattern = prefix + '*.csv'
    matches = glob.glob(pattern)
    if len(matches) == 0:
        raise FileNotFoundError('No files match ' + pattern)
    newest = max(matches, key=os.path.getmtime)
    return newest

def latest_file(prefix, resolution, type="dat"):
    """
    Return the name of the most recent file named like
        <prefix>_<resolution>_mmdd_hhmm.dat
    e.g. latest_file('MK_Hs', '500') -> 'MK_Hs_500_1122_1619.dat'
    """
    # Build the search pattern.  The * matches any characters,
    # so this matches every timestamp for this resolution.
    pattern = prefix + '_' + resolution.strip() + '_*.' + type

    # glob.glob() returns a list of every matching filename
    # (an empty list if there are none).
    matches = glob.glob(pattern)

    # Stop with a clear message if no file matches,
    # rather than failing later with a confusing error.
    if len(matches) == 0:
        raise FileNotFoundError('No files match ' + pattern)

    # Pick the file that was written most recently.
    #   max() normally compares the items themselves, which for strings means
    #   alphabetical order.  key=os.path.getmtime tells max() to compare each
    #   file's modification time (when it was last written) instead.
    #   Notice getmtime has no () here: we're passing the function itself
    #   for max() to call on each filename.
    newest = max(matches, key=os.path.getmtime)
    return newest

def plot_vars(vars_df, cell_size):
    fig, ax = plt.subplots(figsize=(14, 6), dpi=150)
    last_step_secs = vars_df["elapsed_sec"].iloc[-1]
    ax.clear()
    #fig.subplots_adjust(right=0.80)  # leave room for the 3rd axis
    ax.set_title("CLIM470 project - vars over timesteps",
                 fontsize=12, fontweight="bold", pad=22)

    ax.text(0.5, 1.02, "data by Mel, Nate & Lorenzo, plotting by Gary",
        transform=ax.transAxes, ha="center", va="bottom", fontsize=10, color="gray")
    """ax.text(0.5, -0.25, f"{str(cell_size)}-km resolution -- "
                   f"step variables across steps 0 - {last_step_secs}\n"
                   f"avg windspeed (windbarbs) and kinetic energy, across the domain per step"
                   f"\navg geopotential height and max vorticity without edge cells",
        transform=ax.transAxes, ha="center", va="top", fontsize=9, color="black")  """

    # Put the text 8 points below the bottom-center of the x-axis label.
    # xy=(0.5, 0) is the bottom-center of the label's box; xytext=(0, -8) pushes it down 8 points.
    ax.annotate(f"{str(cell_size)}-km resolution -- "
                f"step variables across steps 0 - {last_step_secs}\n"
                f"avg windspeed (windbarbs) and kinetic energy, across the domain per step,"
                f"\navg geopotential height, and max vorticity without edge cells",
                xy=(0.5, 0), xycoords=ax.xaxis.label,
                xytext=(0, -8), textcoords="offset points",
                ha="center", va="top", fontsize=9, color="black")

    # *** add text box to bottom of page
    #fig.subplots_adjust(bottom=0.18)     # plot area now starts 18% up from the bottom
    #fig.text(0.5, 0.03, "TBD",
    #         ha="center", va="bottom", fontsize=12, color="gray")

    x = vars_df["elapsed_sec"] / 43200.0    # will use half days as x
    #ax_co2 = ax_k.twinx()
    # axes.plot parms: [x], y, [fmt], data=None, **kwargs)
    ax.plot(x, vars_df["zeta_max"]*1e6 ,
            color="red", linewidth=2, label="vorticity - scaled by (10^-6 1/s)")
    ax.plot(x, vars_df["kinergy"],
        color="blue", linewidth=2, label="kinetic energy per unit mass- m2/s2 ")
    ax.plot(x, vars_df["windspeed"],
            color="green", linewidth=2, label="average windspeed - knots")

    # twinx() makes a second y-axis on the right that shares the same x-axis
    ax2 = ax.twinx()
    ax2.plot(x, vars_df["geoheight"], color="gray", linewidth=2, label="geoheight")
    ax2.set_ylabel("geoheight (m)", color="gray")
    ax2.tick_params(axis="y", colors="gray")

    # Squish the geoheight line into the middle of the plot.
    # If the data should fill 35% of the axis height (squished by 65%),
    # the axis has to span (data range) / 0.35, centered on the middle of the data.
    g = vars_df["geoheight"]
    mid = (g.min() + g.max()) / 2
    span = max((g.max() - g.min()) / 0.35, 1.0)   # max(..., 1.0) avoids a zero-height axis if the line is flat
    ax2.set_ylim(mid - span / 2, mid + span / 2)

    # Each axes keeps its own legend entries, so collect both lists into one legend
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left")
    ax.tick_params(axis="y", colors="red")
    ax.tick_params(axis="x", colors="green")
    # ax.set_ylim(0,1)
    # ax.set_xlim(0.5, 1.1)

    ax.set_xlabel("model time (half-days)")
    ax.set_xlim(0, x.max())
    # x-axis: an integer date, so no date formatting needed -- just
    # thin the ticks out to roughly one every 10 years
    # ax_k.set_xticks(date[::10])

    ax.legend(loc="upper right")
    ax.grid(True, alpha=0.3)

    fname = f"./varstimeline{cell_size}.png"
    print(f"****  Printing png file: {fname}")
    fig.savefig(
        fname,
        dpi=150,
        bbox_inches="tight",
        facecolor="white"
    )
    plt.close(fig)
    return

def main():
    print(f'starting...')
    resolution = input("enter 500, 250 or 125 to select resolution to plot")
    # need to verify entered data is correct

    dirin='../CLIM470-Project/'
    # --- using it ---
    zDfil = latest_file('MK_Hs', resolution)
    print('Reading', zDfil)
    #    zDfil='MK_Hs' + resolution.strip() + '.dat'
    print(f'filename with resolution =', zDfil)
    csvfilname = latest_file('model_diag', resolution, type="csv")
    df_vars = pd.read_csv(csvfilname)
    n_steps = len(df_vars)                      # one row per step = number of binary steps to read
    # np.arange(n) gives 0, 1, 2, ... n-1: one number per row, increasing from 0
    # df_vars['step_idx'] = np.arange(n_steps)

    # 2. Pre-make one empty array per new column.
    # np.full(n, np.nan) makes n slots, all "not a number" to start with. If the
    # run stops early (a blow-up, say), the unfilled slots stay NaN instead of
    # looking like real zeros.
    windspeed = np.full(n_steps, np.nan)
    geoheight = np.full(n_steps, np.nan)
    kinergy = np.full(n_steps, np.nan)       # mean kinetic energy for each timestep
    zeta_max = np.full(n_steps, np.nan)

    grid_cell_size=int(resolution)      # could also be 500, 250
    nlon=int(6000/grid_cell_size)+1     # +1 includes both edges
    nlat=int(2000/grid_cell_size)+1     # +1 includes both edges
    recl=(nlon*nlat)*4
    z_bin=np.zeros((nlat,nlon))
    huv_bin = np.zeros((nlat, nlon))            # need values for timestamp
    #u_bin=np.zeros((ntime,nlat,nlon))
    #v_bin=np.zeros((ntime,nlat,nlon))

    ds_z_bin = open(dirin+zDfil,'rb')

    # huv_fil='MK_timesteps' + resolution.strip() + '.dat'
    huv_fil = latest_file('MK_TimeSteps', resolution)
    print(f"files locations: {huv_fil},  {zDfil}")
    ds_huv_bin = open(dirin+huv_fil, 'rb')
    # using getsize function os.path module

    # ptovrdd topo file
    file_size = os.path.getsize(dirin+zDfil)
    print("File Size is :", file_size, "bytes")
    # for t in range(ntime):
    tmp = ds_z_bin.read(recl)
    tmp1 = array('f',tmp)
    #tmp2=tmp1[1:-1] #for fortran sequential
    z_bin[:,:]=np.reshape(tmp1,(nlat,nlon))
    #del ds_z_bin,tmp,tmp1

    file_size = os.path.getsize(dirin+huv_fil)
    print("HUV file size: ", file_size, " bytes")
    """
    Fortran stores arrays column-major, so in n_zero(i_nlon, i_nlat, 6) 
    the first index (lon) varies fastest in the file, then lat, then the variable. 
    Written with rec=n, one record holds all 6 layers back to back: 
    the full lon x lat grid for variable 1, then variable 2, and so on. """

    # read gridded model data for each timestep
    plot_steps = n_steps//10

    for i in range(0, (n_steps-1)) :
        nextraw = ds_huv_bin.read(recl * 3)    # recl = nlon*nlat*4 bytes (one layer)
        # 3 layers per timestep
        print("print loop counter for reading UV bin file: ", i)

        last_all_vars = np.frombuffer(nextraw, dtype=np.float32).reshape(3, nlat, nlon)
        U = last_all_vars[0]
        V = last_all_vars[1]
        H = last_all_vars[2]

        wind_speed = np.hypot(U,V)        # speed in every cell (m/s), as before
        # average over all cells in the grid
        mean_knots = wind_speed.mean() * 1.943844   # same thing in knots
        geopot_height = H.mean() * 9.81            # need to verify correctness for this
        # conversion factor: 1 m/s = 1.943844 knots
        MS_TO_KT = 1.943844
        windspeed[i] = mean_knots       # timeseries plot of avg windspeed in knots
        geoheight[i] = geopot_height    # and geo pot height

        # u, v: 2-D arrays in m/s, as before
        ke = 0.5 * (U**2 + V**2)         # calculate kinetic energy per cell from u and v
        kinergy[i] = ke.mean()          # mean ke across all cells for the domain

        # now calculate vorticity, from U and V
        # u, v: 2-D arrays (rows = y, columns = x) in m/s
        # d: grid spacing in METERS (grid_cell_size is in km, so multiply by 1000)
        d = grid_cell_size * 1000.0

        dvdx = np.gradient(V, d, axis=1)    # change in v from column to column (along x)
        dudy = np.gradient(U, d, axis=0)    # change in u from row to row (along y)

        zeta = dvdx - dudy                  # relative vorticity in 1/s (typically around 1e-5)
        zeta_max_noabs = zeta.max()                # largest positive (counterclockwise) value
        zeta_max[i] = np.abs(zeta[1:-1, 1:-1]).max()    # leave out the outer row/column on every side
        # largest magnitude, either sign (usually what "max vorticity" means)
        # we are not using the absolute value of zeta.
        # zeta_max is largest value across the domain

        # Multiplying an ndarray by a number multiplies every element,
        # so U_kt and V_kt are new (5,13) arrays; the originals are unchanged
        U_kt = U * MS_TO_KT
        V_kt = V * MS_TO_KT
        # print("final step num: ", last_all_vars[4,0,0])

        # need to calculate depth deviation to use for H.... should be col_h (water column)
        # H0 is 5km.  and h is topo surface

        if (i % plot_steps) == 0:        # only plotting selected steps
            this_step = df_vars.at[i, "stepnum"]
            this_time = df_vars.at[i, "elapsed_sec"]
            plot_grid(z_bin, H, U_kt, V_kt, grid_cell_size,
                    f'actual step {this_step} at {this_time} seconds elapsed',
                      f"step{i}_plot")
            print(f"plotting for step {i} at actual step {this_step} and time {this_time}")

    # 1. Where is the maximum? (row, column) of the largest |zeta|
    row, col = np.unravel_index(np.abs(zeta).argmax(), zeta.shape)
    print(row, col, zeta[row, col])      # row 0 or the last row, or column 0 or the last column, means an edge effect

    # 2. The maximum without the edge cells
    print(np.abs(zeta[1:-1, 1:-1]).max())

    extra = pd.DataFrame({ 'windspeed': windspeed,
                          'geoheight': geoheight,
                         'kinergy': kinergy,
                         'zeta_max': zeta_max})
    # df_vars = df_vars.merge(extra, on='stepnum', how='left')       # match rows by stepnum, keep every CSV row
    df_vars = df_vars.join(extra)
    plot_vars(df_vars,grid_cell_size)

    # now call timeseries plot and be done

    # topo_fig = plot_topo(z_bin, grid_cell_size)
    # section_fig = plot_section(z_bin, grid_cell_size)

    # test_last_vars = np.frombuffer(nextraw, dtype=np.float32)
    exit(2)

# *************************
# Script Execution (Bottom)
# --------------------------

if __name__ == "__main__":
    print("No args, calling main")
    main()
