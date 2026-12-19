"""Run from the topic code directory with python -B larger_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("molecule","larger","moreholes"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    import larger
    return larger.calculate(*args)

def run(jobs,name):
    f=Path(__file__).resolve().parents[1]/("data_"+name+".jsonl")
    done={tuple(json.loads(x)["job"]) for x in f.read_text().splitlines()} if f.exists() else set()
    jobs=[j for j in jobs if j not in done]
    if not jobs: return
    start=time.monotonic()
    with modal.enable_output(),app.run():
        for row in task.map(jobs,order_outputs=False):
            with f.open("a") as out:
                print(json.dumps(row,allow_nan=False),file=out,flush=True)
            print(round(time.monotonic()-start,2),row["job"], [round(x["best"],6) for x in row["values"]],flush=True)


if __name__=="__main__":
    jobs=[(r,m,8,-1) for r in (3.56,2.7,3.14,3.5,3.58,4) for m in ("mo","project")]
    if "extended" in sys.argv:
        extra=[(r,m,d,t) for r in (3.56,4,2.7,3.14) for m in ("mo","project") for d in (9,10) for t in (1,0)]
        run(extra[:1] if "pilot" in sys.argv else extra[2:3] if "ten" in sys.argv else extra,"extended")
        sys.exit()
    run(jobs[:1] if "pilot" in sys.argv else jobs,"larger")

