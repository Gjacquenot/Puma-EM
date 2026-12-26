#!/bin/bash
###############################################################
# script for Ubuntu 24.04 and 26.04 to compile puma-em        #
# MoM simulator. Also works on recent Debian releases.        #
###############################################################
set -e
cd "$(dirname "$(readlink -f "$0")")"

echo " "
echo "installing Puma-em"
echo "=================="
echo " "
echo " BEWARE: the dependencies are installed with sudo... "
echo " "
echo " press enter to continue, ctrl-C to stop"
read -r
sudo apt-get update
sudo apt-get install $(cat apt-packages.txt)
# actual Puma-em installation
cd ..
make libs
echo " "
echo "=========================================================================="
echo "                         INSTALLATION COMPLETE! "
echo "=========================================================================="
echo " "
