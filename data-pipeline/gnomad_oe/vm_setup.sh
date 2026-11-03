#!/bin/bash
# Startup script: Hail in local mode with the GCS connector and gnomad_methods, on Java 11
# (Hail's supported JVM; on Java 17 the Hail exports ran out of off-heap memory).
set -x
exec > /var/log/gnomad_exp_setup.log 2>&1
# project billed for requester-pays reads
PROJECT=guez-sandbox-aedc
export DEBIAN_FRONTEND=noninteractive
# Hail with ~100 threads exceeds the default 65530 mappings and the JVM aborts.
sysctl -w vm.max_map_count=1048576

apt-get update -qq
apt-get install -y -qq python3-pip python3-venv python3-dev build-essential git liblz4-dev libpq-dev \
    wget gpg apt-transport-https
wget -qO - https://packages.adoptium.net/artifactory/api/gpg/key/public | gpg --dearmor \
    > /etc/apt/trusted.gpg.d/adoptium.gpg
echo "deb https://packages.adoptium.net/artifactory/deb $(awk -F= '/^VERSION_CODENAME/{print $2}' /etc/os-release) main" \
    > /etc/apt/sources.list.d/adoptium.list
apt-get update -qq
apt-get install -y -qq temurin-11-jdk

python3 -m venv /opt/hail
/opt/hail/bin/pip install -q --upgrade pip
/opt/hail/bin/pip install -q 'hail==0.2.139' 'gnomad' polars pyarrow numpy
curl -sSL https://broad.io/install-gcs-connector | /opt/hail/bin/python3 - --gcs-requester-pays-project "$PROJECT" || true
chmod -R a+rwX /opt/hail

mkdir -p /data && chmod 777 /data
echo "SETUP DONE $(date -Is)"
