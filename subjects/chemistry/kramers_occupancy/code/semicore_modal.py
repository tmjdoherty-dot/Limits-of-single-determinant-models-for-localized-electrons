"""Run from the topic code directory with python -B molecule_modal.py."""
import modal, json, time, sys
from pathlib import Path
app=modal.App("shell-counts")
image=(modal.Image.debian_slim(python_version="3.11")
       .pip_install("numpy==1.26.4","scipy==1.13.1","pyscf==2.8.0")
       .env({"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
       .add_local_python_source("molecule","semicore","compression"))

@app.function(image=image,cpu=1,timeout=240)
def task(args):
    import semicore
    return semicore.calculate(*args)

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
    from predict import load
    jobs=[tuple(d["job"]) for d in load()+load("frontier") if d["job"][0] not in ("Th","U")]
    if "pilot" in sys.argv:jobs=[("Ag","I",4),("Au","Au",4),("I","Br",3.3)]
    run(jobs,"semicore")
