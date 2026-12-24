#!/bin/bash
#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

set -eo pipefail

# 1. install dependencies for ROS 2 Jazzy
echo "Setting up system locales and ROS 2 package sources..."
sudo apt-get update
sudo apt-get install -y locales software-properties-common curl
sudo locale-gen en_US en_US.UTF-8
sudo update-locale LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8
export LANG=en_US.UTF-8
sudo add-apt-repository universe -y

# 2. add the ROS 2 repository and key
ROS_APT_SOURCE_VERSION=$(curl -fsSL https://api.github.com/repos/ros-infrastructure/ros-apt-source/releases/latest | grep -F '"tag_name"' | awk -F'"' '{print $4}')
CODENAME=$(. /etc/os-release && echo "$VERSION_CODENAME")
curl -fsSL -o /tmp/ros2-apt-source.deb \
  "https://github.com/ros-infrastructure/ros-apt-source/releases/download/${ROS_APT_SOURCE_VERSION}/ros2-apt-source_${ROS_APT_SOURCE_VERSION}.${CODENAME}_all.deb"
sudo dpkg -i /tmp/ros2-apt-source.deb

# 3. update package index
sudo apt-get update

# 4. install ROS 2 (apt skips it if already installed)
echo "Installing ros-jazzy-ros-base..."
sudo apt-get install -y ros-jazzy-ros-base

# 5. rosdep init and update
echo "Initializing and updating rosdep..."
sudo apt-get install -y python3-rosdep ros-dev-tools
sudo rosdep init || echo "rosdep already initialized."
rosdep update