# import packages that are needed to run the modules
import xarray as xr
import numpy as np
import os
from haversine import haversine

# print utility
def print_iteration(i,every_ith=100):
    if (i % every_ith) == 0:
        print(i)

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

# Function to calculate the weighted average along an array's index
def nanaverage(a, axis=None, weights=None, returned=False):
    """
    Compute the weighted average along the specified axis, ignoring NaN values.
    
    Parameters:
    - a : array_like
        Data to compute the average of.
    - axis : int, optional
        Axis along which to compute the average. Default is to average over the flattened array.
    - weights : array_like, optional
        An array of weights associated with the values in `a`.
    - returned : bool, optional
        If True, the sum of weights is returned in addition to the average.
        
    Returns:
    - weighted average : ndarray or scalar
        The weighted average of the array elements.
    - sum of weights : scalar, optional
        Only returned if `returned` is True.
    """
    # Ensure the input is a numpy array
    a = np.asarray(a)

    # If weights are provided, ensure it is a numpy array and broadcastable to 'a'
    if weights is not None:
        weights = np.asarray(weights)
        if weights.shape != a.shape:
            raise ValueError("weights should have the same shape as a.")
    
    # Mask NaN values in the input array
    mask = ~np.isnan(a)

    # If no weights provided, perform a simple average, ignoring NaNs
    if weights is None:
        weights = np.ones_like(a)

    # Apply the mask to both data and weights
    masked_a = np.where(mask, a, 0)
    masked_weights = np.where(mask, weights, 0)

    # Compute the weighted average
    weighted_avg = np.sum(masked_a * masked_weights, axis=axis) / np.sum(masked_weights, axis=axis)

    if returned:
        # Return the weighted average and the sum of weights
        return weighted_avg, np.sum(masked_weights, axis=axis)
    else:
        # Return only the weighted average
        return weighted_avg
    
# Function to take a slice between two years with dt64 type
def dt64_yrslice(lower_yr=1985,upper_yr=2015):
    slice_range=[str(int(lower_yr))+'-01-01',str(int(upper_yr))+'-12-31']
    sliceout=slice(slice_range[0],slice_range[1])
    return(sliceout)

# Function to load all files in a directory by extension
def list_load_files_by_extension(path=".", extension=".nc"):
    """
    Lists all files with a given extension in a specified directory.

    Parameters:
        path (str): The directory to search in. Defaults to the current directory (".").
        extension (str): The file extension to filter by. Defaults to ".nc".

    Returns:
        list: A list of file names with the specified extension.
    """
    if not extension.startswith("."):
        extension = f".{extension}"  # Ensure the extension starts with a dot.

    try:
        # List all files in the directory with the specified extension
        files = [f for f in os.listdir(path) if f.endswith(extension) and os.path.isfile(os.path.join(path, f))]
        return files
    except FileNotFoundError:
        print(f"Error: The directory '{path}' does not exist.")
        return []
    except PermissionError:
        print(f"Error: Permission denied to access the directory '{path}'.")
        return []
    
# function that checks to see whether a specific path exists locally
# returns True or False boolean
def path_exists_locally(path: str) -> bool:
    """
    Check if a directory path exists locally.

    Parameters:
        path (str): Path to the directory.

    Returns:
        bool: True if the directory exists, False otherwise.
    """
    return os.path.exists(path)

# Function to calculate the distance between two global locations
# using the haversine formula
def distance_between_locations(lon1,lat1,lon2,lat2):
    
    # lon/lat inputs need to be pandas dataframes
    
    # make sure that we have the right length input datasets
    if (len(lon1)!=len(lat1)) or (len(lon2)!=len(lat2)):
        error('Station lengths input to function are not internally consistent')
    # if we have the right lengths, initialize
    else:
        nloc1,nloc2=len(lon1),len(lon2)
        
    # initialize the output array
    distance=np.zeros((nloc1,nloc2),dtype='float')*np.nan
    
    # loop over each of the first location indices
    for jj in range(nloc1):
        
        # get the geocoordinates for the jjth location
        jjloc=(lat1.iloc[jj],lon1.iloc[jj])
        
         # loop over the second set of locations
        for kk in range(nloc2):
        
            # get the geocoordinates for the kkth location
            kkloc=(lat2.iloc[kk],lon2.iloc[kk])
            
            # calculate the distance between jj and kk, in kilometers
            distance_km=haversine(jjloc, kkloc)
            distance[jj,kk]=distance_km
    
    # go back to the above program level
    return(distance)