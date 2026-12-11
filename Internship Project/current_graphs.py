import glob
import re
import matplotlib.pyplot as plt

failai = sorted(glob.glob("current_vs_time*.txt"))

if not failai:
    print("Failų nerasta! Patikrinkite, ar skriptas yra tame pačiame aplanke kaip .txt failai.")
else:
    plt.figure(figsize=(10, 6))

    for failas in failai:
        match = re.search(r"time([0-9.]+)\.txt", failas)
        itampa = match.group(1) if match else "?"

        laikas = []
        srove = []

        with open(failas, "r") as f:
            next(f)  
            for eilute in f:
                dalys = eilute.strip().split()
                if len(dalys) >= 2:
                    laikas.append(float(dalys[0]))
                    srove.append(float(dalys[1]))

        plt.plot(laikas, srove, label=f"U = {itampa} V")

    plt.xlabel("Laikas (s)")
    plt.ylabel("Srovė (A)")
    plt.title("Srovės priklausomybė nuo laiko")
    plt.legend(title="Įtampa")
    plt.grid(True)
    plt.tight_layout()
    
    plt.show()