"""Run the three steady heat problems on both meshes. No figure extraction or analysis."""
import os
import subprocess
import time

from heat import ROOT, CASES, MESHES, digest, prepare, read, write_json


def run_case(case, nx):
    directory = prepare(case, nx)
    rel = directory.relative_to(ROOT)
    app = ROOT.parents[3] / "palm-opt"
    cmd = [str(app), "-i", "step2_1.i", f"Mesh/nx={nx}",
           f"conductivity_file={rel}/conductivity.csv", f"Outputs/file_base={rel}/heat",
           "--color", "off"]
    write_json(directory / "command.json", cmd)
    write_json(directory / "execution.json", dict(completed=False))
    print(f"Running {case}, {nx} elements", flush=True)
    log = directory / "heat.log"
    stamp = time.time_ns()
    with log.open("w") as stream:
        proc = subprocess.run(cmd, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
                              env=dict(os.environ, OMP_NUM_THREADS="1"))
    message = log.read_text()
    if proc.returncode or "Aborting as solve did not converge" in message:
        raise RuntimeError(f"{log}\n{message[-1600:]}")
    raw = ["heat.csv", "heat_profile_0001.csv", "heat.e"]
    for name in raw:
        path = directory / name
        if not path.is_file() or not path.stat().st_size or path.stat().st_mtime_ns < stamp:
            raise RuntimeError(f"Missing or stale output {path}. Check {log}")
    if read(directory / raw[0])["time"][-1] != 1 or len(read(directory / raw[1])) != nx+1:
        raise RuntimeError(f"Incomplete steady solve in {directory}")
    write_json(directory / "execution.json", dict(
        completed=True, elapsed_s=(time.time_ns()-stamp)/1e9,
        application_sha256=digest(app), input_sha256=digest(ROOT / "step2_1.i"),
        files={name: digest(directory / name)
               for name in ["conductivity.csv", "case.json", *raw[:2]]}))


if __name__ == "__main__":
    for elements in MESHES:
        for name in CASES:
            run_case(name, elements)
