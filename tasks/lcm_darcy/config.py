MESH = "permeameter.msh"
MESH_UNITS = "m"
RESIN = dict(rho=960., mu=.071)  
AIR = dict(rho=1.205, mu=1.8e-5)  
REINFORCEMENT = {
    "domain1": dict(porosity=.604, K1=163e-12, K2=50.3e-12, angle=0),
    "domain2": dict(porosity=.468, K1=28.6e-12, K2=3.4e-12, angle=0),
}
INITIAL = dict(velocity=(0.,0.), pressure=100000, alpha=0.)
BOUNDARIES = {
    "inlet": dict(type="pressure_inlet", pressure=191000, alpha=1.),
    "outlet": dict(type="pressure_outlet", pressure=100000),
    "sides": dict(type="empty"),
}
FLOW_MODEL = "Darcy"
TIME = dict(end_time=120., delta_t=1e-7, adaptive=True, max_delta_t=.1,
            max_co=.3, max_alpha_co=.3)
OUTPUT = dict(mode="time", interval=.25)
STOP = dict(full_value=None)
PIMPLE = dict(outer_correctors=15, correctors=2, non_orthogonal_correctors=1,
              momentum_predictor=True)
SOLVERS = dict(pressure_tolerance=1e-10)
