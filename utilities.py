# import packages that are needed to run the modules
import xarray as xr
import numpy as np

# Function to calculate weighted global mean
def xr_global_mean_weighted(ds,lon='lon',lat='lat'):

    # find the cosine (area) weighting over latitude
    weights = np.cos(np.deg2rad(ds[lat]))
    
    # calculate the global mean of the desired METRIC
    weighted_ds=ds.weighted(weights).mean((lon, lat))
    
    # return weighted data structure to above program level
    return(weighted_ds)