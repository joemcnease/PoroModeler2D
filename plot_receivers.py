import os
import sys
import argparse

import numpy as np
import matplotlib.pyplot as plt


def read_plot_details(filename='OUTPUT/plot_details.dat'):
    d = np.loadtxt(filename, unpack=True)
    return d[0], d[1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=str, default="seis")
    parser.add_argument("prefix", type=str, default="Pf")
    parser.add_argument("mult", type=float, default=3e4)
    args = parser.parse_args()

    # Plot info
    d0, d1 = read_plot_details()
    npml   = d0[0]
    nt, dt = d0[1], d1[1]
    nx, nz = d0[2], d1[2]
    dx, dz = d0[3], d1[3]
    sx, sz = d0[4], d1[4]
    nrec   = d0[5]
    rx, rz = d0[6:], d1[6:]

    # Files containing data
    files = os.listdir(args.folder)
    files = [os.path.join(args.folder, f) for f in files if args.prefix in f]
    files = sorted(files)

    fig, axs = plt.subplots(1, 1)
    axs.set_xlim([0, nx*dx])
    axs.set_xlabel("X [m]", fontsize=16)
    axs.set_ylabel("t [s]", fontsize=16)

    for i, file in enumerate(files):
        if not os.path.isfile(file):
            sys.exit(f"{file} is not a file! Please make sure path is correct.")

        offset = rx[i]

        with open(file, 'r') as f:
            data = np.loadtxt(f, unpack=True)
            axs.plot(offset + data[1]*args.mult, data[0], 'k')
            axs.fill_betweenx(data[0], offset, offset + data[1]*args.mult,
                              where=((offset + data[1]*args.mult) > offset),
                              color='k')

    axs.set_ylim([0, nt*dt])
    axs.grid(axis='y')
    axs.invert_yaxis()
    plt.show()


if __name__ == "__main__":
    main()
