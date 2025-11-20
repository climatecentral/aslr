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

# define functions to use xarray to convert longitudes from 0-360E to 180W-180E, and vice-versa
# From solution at https://stackoverflow.com/questions/53345442/about-changing-longitude-array-from-0-360-to-180-to-180-with-python-xarray
def xr_convert_lon_to180(ds,lonkey='lon'):
    dsort=ds.copy(deep=True)
    lon360=ds[lonkey]
    lon180 = (lon360-1e-6 + 180) % 360 - 180
    dsort.coords[lonkey] = lon180
    dsort = dsort.sortby(dsort[lonkey])
    return(dsort)

# Function to calculate (for xarray) the anomaly relative to a slice over time, but more general
def xr_anomaly_slice(ds,dim_key='time',slice_in=slice(1991,2020)):
    ds_anom = ds - ds.sel({dim_key: slice_in}).mean(dim_key)
    return(ds_anom)