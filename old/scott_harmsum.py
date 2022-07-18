import numpy as np


def harm_fold(powers):
    """
    harm_fold(powers):
        This is a incoherent harmonic summing generator for the the input
            power array 'powers'.  After initialization, each call to the
            generator increases the number of harmonics summed by a power
            of two.  The first call sums 2 harmonics.  The returned values
            are the number of harmonics summed and the summed harmonics.
            The number of bins in the returned array is the same as in
            the original array.
    """
    fold = 2  # The number of harmonics to sum
    bins = np.arange(len(powers))
    newpowers = powers.copy()  # Copy the original powers (i.e. fold=1)
    while 1:
        # Note:  we only have to sum the harmonics with the odd
        #   numerators since the others were added in the earlier folds
        for harm in np.arange(1, fold, 2):
            frac = float(harm) / float(fold)
            harm_bins = np.round(bins * frac).astype(np.int32)
            newpowers += powers[harm_bins]
        yield (fold, newpowers)
        fold *= 2  # double the number of harmonics in prep for the next call


if __name__ == "__main__":
    from Pgplot import *

    # Set some of the parameters
    N = 99312  # number of bins in powers
    # N = 46000000
    numharm = 7  # number of harmonics that the signal has
    hifreq = 9187  # the bin of the highest harmonic
    lofreq = float(hifreq) / numharm
    amp = 10.0  # the power in each harmonic
    plot = True

    # The following gives mean = 1 and std = 1 exponential variates
    # just like properly normalized power spectra
    powers = np.random.standard_exponential(N)
    # Compute the bins where we will put the harmonics
    bins = np.round(np.arange(1, numharm + 1) * lofreq).astype(np.int32)
    # Add the harmonics to the noise
    powers[bins] += amp
    if plot:
        plotxy(powers, rangey=[0.0, 1.1 * powers.max()], labx="Freq", laby="Power")
        closeplot()

    # Check the unsummed powers
    harm = 1
    pred_mean = harm
    pred_std = np.sqrt(harm)
    am = powers.argmax()
    print(
        "%-3d harms summed:  Max pow = %-6.1f at harm %-6.2f (S/N = %6.2f)"
        % (harm, powers[am], am / lofreq, (powers[am] - pred_mean) / pred_std)
    )

    # Initialize the harmonic summing generator
    harmsum = harm_fold(powers)

    # Now start the harmonic sums
    while harm < 128:
        # Call the next harmonic fold
        (harm, powers) = next(harmsum)
        pred_mean = harm
        pred_std = np.sqrt(harm)
        # If amp=0, the following should confirm that we understand the statistics
        # print powers.mean(), pred_mean, powers.std(), pred_std
        am = powers.argmax()
        print(
            "%-3d harms summed:  Max pow = %-6.1f at harm %-6.2f (S/N = %6.2f)"
            % (harm, powers[am], am / lofreq, (powers[am] - pred_mean) / pred_std)
        )
        if plot:
            plotxy(powers, rangey=[0.0, 1.1 * powers.max()], labx="Freq", laby="Power")
            closeplot()
