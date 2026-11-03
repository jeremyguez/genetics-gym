"""Working folder of the pipeline: $GNOMAD_OE_WORK (default /data, the VM data disk)."""

import os

WORK = os.environ.get("GNOMAD_OE_WORK", "/data")
INPUTS = f"{WORK}/inputs"
NONUKB_RAW = f"{WORK}/inputs_nonukb_raw"
RESULTS = f"{WORK}/results"


def hail_init(cores, name, memory):
    import hail as hl

    hl.init(
        master=f"local[{cores}]",
        quiet=True,
        log=f"{WORK}/hail_{name}.log",
        tmp_dir=f"{WORK}/tmp",
        spark_conf={"spark.driver.memory": memory, "spark.local.dir": f"{WORK}/spark"},
    )
