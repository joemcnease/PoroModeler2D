import os
import sys
import argparse

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

from scipy.io import FortranFile


def normalize(x, a, b):
    return (b-a)*((x-x.min())/(x.max()-x.min())) + a


def read_plot_details(filename='OUTPUT/plot_details.dat'):
    d = np.loadtxt(filename, unpack=True)
    return d[0], d[1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dir", type=str, default="OUTPUT/Pf")
    args = parser.parse_args()

    # Relative cutoff amplitude for display
    ampmax = 0.1

    d0, d1 = read_plot_details()
    npml   = d0[0]
    nt, dt = d0[1], d1[1]
    nx, nz = d0[2], d1[2]
    dx, dz = d0[3], d1[3]
    sx, sz = d0[4], d1[4]
    nrec   = d0[5]
    rx, rz = d0[6:], d1[6:]

    dtype = np.float32

    files = os.listdir(args.dir)
    files = [f"{args.dir}/{f}" for f in files]
    files = sorted(files)

    vm = -1e-10
    for i in range(len(files)):
        f = FortranFile(files[i], 'r')
        data = f.read_reals(dtype)
        vmax = np.max(np.abs(data))
        if vmax > vm:
            vm = vmax

    fig, axs = plt.subplots(1, 1)
    axs.set_xlabel("X [m]")
    axs.set_ylabel("Z [m]")

    axs.hlines([npml*dz, (nz-npml)*dz], npml*dx, (nx-npml)*dx,
               colors='k', linestyles='dashed')
    axs.vlines([npml*dx, (nx-npml)*dx], npml*dz, (nz-npml)*dz,
               colors='k', linestyles='dashed')
    axs.scatter(rx, rz, marker='v', c='g', s=15)

    ims = []
    for i in range(len(files)):
        f = FortranFile(files[i], 'r')
        data = f.read_reals(dtype)
        data = np.reshape(data, [int(nz+1), int(nx+1)], order="F")
        data = data / vm
        im = axs.imshow(data, cmap='seismic', vmin=-ampmax, vmax=ampmax, animated=True,
                        extent=(0, nx*dx, nz*dz, 0), aspect='equal')

        ims.append([im])

    ani = animation.ArtistAnimation(fig, ims, interval=50, blit=True)
    ani.save(f"{args.dir}_animation.mp4")


if __name__ == "__main__":
    main()
