#!/usr/bin/env bash

# 1. Define the location where you want the database directory to reside
export ANTIGEN_GARNISH_DIR="/home/ec2-user/antigen.garnish"

# 2. Navigate to your home directory and download the structured tarball from their mirror
cd ~
curl -fsSL "https://s3.amazonaws.com/get.rech.io/antigen.garnish-2.3.0.tar.gz" | tar -xvz

# 3. Secure folder permissions as recommended by the authors
chmod 700 -R "$ANTIGEN_GARNISH_DIR"

