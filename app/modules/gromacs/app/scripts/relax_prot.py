from openmm.app import PDBxFile, ForceField, Simulation,Modeller,element,PDBFile
from openmm import LangevinMiddleIntegrator, LocalEnergyMinimizer
import mdtraj as md



FILENAME = "1z95_px.cif"
PATH = f"/home/gromacs/shared_files/sources/target/{FILENAME}"
cif = PDBxFile(PATH)
ff = ForceField("amber99sbildn.xml")
modeller = Modeller(
    cif.topology,
    cif.positions
)

modeller.addHydrogens()
system = ff.createSystem(modeller.topology)
sim = Simulation(modeller.topology, system, LangevinMiddleIntegrator(300, 1, 0.002))
sim.context.setPositions(modeller.positions)
LocalEnergyMinimizer.minimize(sim.context, maxIterations=1000)

state = sim.context.getState(getPositions=True)
post_modeller = Modeller(modeller.topology, state.getPositions())
post_modeller.delete([atom for atom in modeller.topology.atoms() if atom.element == element.hydrogen])

out_path = PATH.replace(".cif",".pdb")
with open(out_path, "w") as f:
    PDBFile.writeFile(post_modeller.topology, post_modeller.positions, f)


ORIG_PATH = PATH.replace("cif","pdb")
base = md.load(ORIG_PATH)
relaxed = md.load(out_path)

heavy = relaxed.topology.select("not element H")

relaxed.superpose(
    base,
    atom_indices=heavy
)

relaxed.save_pdb(out_path)