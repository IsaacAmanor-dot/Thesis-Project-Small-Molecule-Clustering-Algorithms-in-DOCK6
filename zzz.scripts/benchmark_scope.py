"""Resource-limited large-scale benchmarking policy."""

REASON = "MPI EDS OFF excluded at 500k and 1M due to computational cost"


def excluded(case):
    return (
        case["testset"] in ("500k", "1M")
        and case["execution_mode"] == "mpi_eds_off"
    )
