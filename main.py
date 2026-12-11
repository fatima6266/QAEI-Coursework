# Quantification of Aerospace Environmental Impact 
# Tutorial 1 - Missions and Emissions 
print("Tutorial 1")

# Import Packages 
import math 
import numpy as np 
import scipy
import xarray as xr
from openap import prop, FuelFlow, Drag
from openap import drag
import os
import sys 

data_path = sys.argv[1]

os.makedirs("Results_Basic", exist_ok=True)
os.makedirs("Results_Advanced", exist_ok=True)

# Aircraft Data Specification 
# Premium Airline - Gulfstream G650ER
aircraft = "Gulfstream G560ER"
maximum_takeoff_weight = 47 #tonnes 
fuel_capacity = 21.9 #tonnes
cruise_mach_number = 0.88
aircraft_range = 13900 #km
cruise_ceiling = 51000 #ft
typical_seating = 19
estimated_cruise_L_D = 17
wingspan = 30.35 #metres 
base_operating_mass = 24494 #kg

# Engine Data Specification 
engine = "Rolls-Royce BR725"
number_of_engines = 2

# Airport Data
origin = "LAX"
destination = "JMK"

# Airline Information 
airline = "Premium"
data_name = "Long"
load_factor = 0.60

# conversion from longitude and latitude to coordinates: degrees + (minutes/60) + (seconds/3600)

LAX_latitude = 33 + (56/60) + (33/3600)
LAX_longitude = -(118 + (24/60) + (29/3600))

JMK_latitude = 37 + (26/60) + (6/3600)
JMK_longitude = 27 + (26/60) + (53/3600)

origin_coordinates = (LAX_latitude, LAX_longitude)
destination_coordinates = (JMK_latitude, JMK_longitude)

#print("Aircraft:", aircraft)
#print("Engine:", engine)
#print("Route:", origin, "to", destination)
#print("Cruise Mach:", cruise_mach_number)
#print("Dataset:", data_name)

# LTO data
# takeoff, climb-out, approach, idle
fuel_flow_LTO_EI = [0.789, 0.650, 0.221, 0.085] #kg/s
NOx_LTO_EI = [16.92, 13.32, 7.81, 3.38] #g/kg 
nvPM_LTO_EI = [216.7, 227.3, 20.8, 22.4] #mg/kg
nvPM_number_LTO_EI = [1.13e15, 1.65e15, 1.09e15, 1.34e15] #(#/kg) 

# LTO calculations 
LTO_times = [0.7*60, 2.2*60, 4*60, 26*60]

LTO_fuel_burn = 0

for i in range(4):
    LTO_fuel_burn += (number_of_engines* fuel_flow_LTO_EI[i] * LTO_times[i])

#print("Total LTO fuel burn:", LTO_fuel_burn, "kg")

# Characterising the mission: LTO
def calc_LTO(ei_vec, fuel_flow_vec):
    E_LTO = 0
    for i in range(4):
        E_LTO += number_of_engines * ei_vec[i] * fuel_flow_vec[i] * LTO_times[i]
    return E_LTO  # E_LTO = emissions during LTO

# NOx_LTO
NOx_LTO = calc_LTO(NOx_LTO_EI, fuel_flow_LTO_EI)

# nvPM_LTO
nvPM_LTO = calc_LTO(nvPM_LTO_EI, fuel_flow_LTO_EI)

# nvPM_number_LTO
nvPM_number_LTO = calc_LTO(nvPM_number_LTO_EI, fuel_flow_LTO_EI)

#print("LTO NOx emissions:", NOx_LTO, 'g')
#print("LTO nvPM mass emissions", nvPM_LTO, "mg")
#print("LTO nvPM number emissions", nvPM_number_LTO, "particles")

# Characterising the Mission: Time and Distance
def cruise_mission(origin, destination, mach):

    R_earth = 6371 #km 
    distance = R_earth * np.arccos((np.sin(np.radians(LAX_latitude)) * np.sin(np.radians(JMK_latitude))) + (np.cos(np.radians(LAX_latitude)) * np.cos(np.radians(JMK_latitude)) * np.cos(np.radians(JMK_longitude-LAX_longitude))))

    gamma = 1.4 
    R_air = 287 #Jkg^-1K^-1
    T = 216.65 #K

    a = np.sqrt(gamma * R_air * T) #speed of sound
    V = cruise_mach_number * a #cruise_speed

    flight_time = ((distance * 1000) / V)/3600

    return distance, flight_time 

distance, flight_time = cruise_mission(origin_coordinates, destination_coordinates, cruise_mach_number)

#print("Origin:", origin)
#print("Destination:", destination)
#print("Cruise Mach:", cruise_mach_number)
#print("distance:", distance, "km")
#print("Flight time:", flight_time, "hours")

# Calculate mean cruise fuel flow 
mass_per_passenger = 100 #kg
passenger_mass = typical_seating * load_factor * mass_per_passenger # total passenger mass
mass_initial = base_operating_mass + passenger_mass

def cruise_fuel(L_over_D, distance, mass_initial):
   
    g = 9.81
    LHV = 42.8e6 #J/kg
    eta_o = 0.30
    C = g / (L_over_D * LHV * eta_o)
    fuel_burn = mass_initial * (np.exp(C*(distance*1000))-1)
    return fuel_burn

fuel_burn_cruise = cruise_fuel(estimated_cruise_L_D, distance, mass_initial)

#print("Passenger mass:", passenger_mass, "kg")
#print("Aircraft empty mass:", mass_initial, "kg")
#print("Cruise fuel burn:", fuel_burn_cruise, "kg")

# Cruise Emissions: CO2, H20, SOx

EI_CO2 = 3.16
EI_H20 = 1.24
FSC = 0.0006

CO2_cruise_emissions = EI_CO2 * fuel_burn_cruise
H20_cruise_emissions = EI_H20 * fuel_burn_cruise
mcruise_SO2 = 0.98 * FSC * fuel_burn_cruise * (64/32)
mcruise_SO4 = 0.02 * FSC * fuel_burn_cruise * (96/32)

#print("CO2:", CO2_cruise_emissions, "kg")
#print("HO2:", H20_cruise_emissions, "kg")
#print("SO2:", mcruise_SO2, "kg")
#print("SO4:", mcruise_SO4, "kg")

# Cruise Emission: Fuel Flow - BFFM2
# ft to m = /0.3048
cruise_fuel_flow = fuel_burn_cruise / (flight_time * 3600 * number_of_engines) # per engine

T = 216.65 #K
P = 11053 #Pa

theta_amb = T/288.15
delta_amb = P/101325

fuel_flow_SL = cruise_fuel_flow * ((theta_amb**3.8)/delta_amb)*(np.exp(0.2 * (cruise_mach_number**2)))

#print("cruise fuel flow per engine", cruise_fuel_flow, "kg/s")
#print("theta ambient", theta_amb)
#print("Delta Ambient", delta_amb)
#print("Sea Level equivalent fuel flow", fuel_flow_SL, "kg/s")

# Cruise Emissions NOx - BFFM2

fuel_flow_LTO = np.array([0.085, 0.221, 0.650, 0.789])
NOx_EI_LTO = np.array([3.38, 7.81, 13.32, 16.92])

def NOx_EI(ei_vec, M, T, p, ff):

    theta_amb = T/288.15
    delta_amb = p/101325

    fuel_flow_SL = cruise_fuel_flow * ((theta_amb**3.8)/delta_amb)*np.exp(0.2 * (cruise_mach_number**2))
    EI_NOx_SL = np.exp(np.interp(np.log(fuel_flow_SL), np.log(fuel_flow_LTO), np.log(ei_vec)))

    q = 0
    H = -19 * (q - 0.0063)

    EI_NOx_cruise = EI_NOx_SL * ((delta_amb**1.02 / theta_amb**3.3)**0.5) * np.exp(H)

    return EI_NOx_cruise


NOx_EI_cruise = NOx_EI(NOx_EI_LTO, cruise_mach_number, T, P, cruise_fuel_flow)

#print("Cruise NOx EI:", NOx_EI_cruise, "g/kg")

# Calculate total cruise NOx emissions
NOx_cruise = NOx_EI_cruise * fuel_burn_cruise
#print("Total cruise NOx emissions:", NOx_cruise, "g")

# cruise emissions: nvPM - Basic Method - BFFM2

fuel_flow_LTO = np.array([0.085, 0.221, 0.650, 0.789])
nvPM_LTO_EI = [216.7, 227.3, 20.8, 22.4] 
nvPM_number_LTO_EI = [1.13e15, 1.65e15, 1.09e15, 1.34e15]
ei_mat = np.array([nvPM_LTO_EI, nvPM_number_LTO_EI])

def nvPM_EI(ei_mat,M,T,p,kwargs):
    fuel_flow_SL = kwargs["ff_SL"]
    nvPM_mass_cruise = np.exp(np.interp(np.log(fuel_flow_SL), np.log(fuel_flow_LTO), np.log(ei_mat[0])))
    nvPM_number_cruise = np.exp(np.interp(np.log(fuel_flow_SL), np.log(fuel_flow_LTO), np.log(ei_mat[1])))
    return nvPM_mass_cruise, nvPM_number_cruise

kwargs = {"ff_SL": fuel_flow_SL}
nvPM_mass_cruise, nvPM_number_cruise = nvPM_EI(ei_mat, cruise_mach_number, T, P, kwargs)
annual_nvPM_number_basic = nvPM_number_cruise * ((fuel_burn_cruise) * 2 * 365)
print("Annual nvPM number Emissions =", f"{annual_nvPM_number_basic:.2e}", "particles/year")
# print(nvPM_EI(ei_mat, cruise_mach_number, T, P, kwargs))
# Basic Outputs
annual_fuel_burn = fuel_burn_cruise * 365 * 2
annual_NOx = (NOx_cruise * 10**-3) * 2 * 365
annual_CO2 = CO2_cruise_emissions * 2 * 365
print("Annual Fuel Burn =", f"{annual_fuel_burn:.2e}", "kg/year")
print("Annual NOx Emissions =", f"{annual_NOx:.2e}", "kg/year" )
print("Annual CO2 Emissions =", f"{annual_CO2:.2e}", "kg/year")

# Advanced Method 1 - openap PERFORMANCE MODEL - Fuel Burn
aircraft = prop.aircraft("GLF6")
fuel_model = FuelFlow("GLF6", eng="BR700-725A1-12")

mean_cruise_mass = ((2 * mass_initial) + fuel_burn_cruise) / 2
TAS = cruise_mach_number * np.sqrt(1.4 * 287 * T)
#print(mean_cruise_mass)
fuel_flow_advanced = fuel_model.enroute(mass=mean_cruise_mass, tas=TAS*1.944, alt= 51000, vs=0, acc=0)
annual_fuel_burn_advanced = fuel_flow_advanced * flight_time * 2 * 365 *3600

#print("OpenAP fuel flow =", fuel_flow_advanced, "kg/s")
print("Advanced annual fuel burn =", f"{annual_fuel_burn_advanced:.2e}", "kg/year")

drag_model = Drag("GLF6")
cruise_drag = drag_model.clean(mass=mean_cruise_mass, tas=TAS*1.944, alt=51000)
L_D_advanced = (mean_cruise_mass * 9.81)/cruise_drag
#print(TAS*1.944)
LHV = 42.8e6
eta_advanced = (cruise_drag * TAS) / (fuel_flow_advanced * LHV)
delta_fuel_burn = (((fuel_flow_advanced*flight_time*3600) - fuel_burn_cruise)/ (fuel_burn_cruise)) * 100
Advanced_Annual_CO2_Emissions = annual_fuel_burn_advanced * 3.16

print("Advanced Annual CO2 Emissions =", f"{Advanced_Annual_CO2_Emissions:.2e}", "kg/year")
#print("mean cruise mass", mean_cruise_mass)
#print("advanced cruise drag", cruise_drag)
#print("advanced L/D", L_D_advanced)
#print("advanced overall efficiency", eta_advanced)
#print("fuel burn difference", delta_fuel_burn)

# Advanced Method - pycycle for NOx emissions (P3T3 Method)

cruise_thrust = 15947.33 # at cruise Thrust = Drag (2 engines)
P3_cruise = 55.879 * 6895 # psi to pa
T3_cruise = 1156.123 * (5/9) # degrees rankine to Kelvin
q = 0
OPR = 26.2

# using MEEM for groundreference 
T3_SL = T3_cruise
P3_SL = 101325 * ((1 + 0.88*((T3_SL/288.15)-1))**(1.4/(1.4-1)))
thrust_Ratio_SL_NOx = ((P3_SL/101325)-1)/(OPR-1)

# interpolate for EI
percent_thrust_LTO = [0.07, 0.30, 0.85, 1.00]
FNOx_LTO_EI = [3.38, 7.81, 13.32, 16.92]
NOx_SL_EI = np.interp(thrust_Ratio_SL_NOx, percent_thrust_LTO, FNOx_LTO_EI)

NOx_EI_cruise_advanced = NOx_SL_EI * ((P3_cruise/P3_SL)**0.4) * np.exp(-19*(q-0.00634))  # q=0 at cruise
Advanced_annual_NOx_emissions = (NOx_EI_cruise_advanced / 1000) * annual_fuel_burn_advanced
#print(NOx_EI_cruise_advanced)
print("Advanced Annual NOx Emissions =", f"{Advanced_annual_NOx_emissions:.2e}", "kg/year")

# Cruise emissions: nvPM - Advanced Method - MEEM
# Data card 
OPR = 26.2
Rated_thrust = 75.7 #kN
bypass_ratio = 4.4 
thrust_LTO = [100, 85, 30, 7]

# ISA Relationships
T_altitude = 288.25 * 0.751865
P_altitude = 101325 * 0.223361 * np.exp(-((51000-36089)/(20806)))

T_total_altitude = T_altitude * (1 + ((1.4-1)/2)* cruise_mach_number**2)
P_total_altitude = P_altitude * ((1 + ((1.4-1)/2)* cruise_mach_number**2)**(1.4/(1.4-1)))

P3_altitude = P_total_altitude * (1 + (0.95*(OPR-1)))
T3_altitude = T_total_altitude * (1 + ((1/0.88)*((P3_altitude/P_total_altitude)**((1.4-1)/1.4)-1)))

# Ground Ratio conditions estimation
T_GR_ambient = 288.15 #K    
P_GR_ambient = 101325 #Pa

T3_GR = T3_altitude
P3_GR = P_GR_ambient * (1 + (0.88*((T3_GR/T_GR_ambient)-1)))**(1.4/(1.4-1))
#print("P3_GR", P3_GR)
F_GR = ((((P3_GR/P_GR_ambient)-1)/(OPR -1)) * Rated_thrust)

#Interpolation - 4 point method
F_GR = max(7, min(F_GR, 100))
nvPM_EI_GR = np.interp(F_GR, thrust_LTO, nvPM_LTO_EI)
nvPM_number_EI_GR = np.interp(F_GR, thrust_LTO, nvPM_number_LTO_EI)

#Transportation - Flight to Ground 
nvPM_EI_altitude = (nvPM_EI_GR * (P3_altitude/P3_GR)**1.35 * 1.1**2.5)
nvPM_number_EI_altitude = (nvPM_EI_altitude * (nvPM_number_EI_GR/nvPM_EI_GR))
#print(nvPM_number_EI_altitude)

#Total flight cruise emissions nvPM mass/number
advanced_nvPM_total_cruise_emissions = nvPM_EI_altitude * annual_fuel_burn_advanced
advanced_nvPM_number_total_cruise_emissions = nvPM_number_EI_altitude * annual_fuel_burn_advanced

#print("Cruise nvPM mass emissions", nvPM_total_cruise_emissions, "mg")
#print("Cruise nvPM number emissions", nvPM_number_total_cruise_emissions, "#")

#Total Flight Emissions
#print("Total flight nvPM mass emissions", nvPM_total_cruise_emissions , "mg")
#print("Total flight nvPM number emissions", nvPM_number_total_cruise_emissions , "#")

advanced_annual_nvPM = advanced_nvPM_total_cruise_emissions
advanced_annual_number_nvPM = advanced_nvPM_number_total_cruise_emissions
print("Advanced Annual nvPM number Emissions =", f"{advanced_annual_number_nvPM:.2e}", "particles/year")

# SAF calculations - basic

Annual_SAF_fuel_burn = fuel_burn_cruise * 2 * 365
Annual_SAF_CO2 = annual_CO2
Annual_SAF_NOx = annual_NOx * 0.95 
Annual_SAF_nvPM_number = annual_nvPM_number_basic * 0.5

print("Annual SAF fuel burn", f"{Annual_SAF_fuel_burn:.2e}", "kg/year")
print("Annual SAF CO2 Emissions", f"{Annual_SAF_CO2:.2e}", "kg/year")
print("Annual SAF NOx Emissions", f"{Annual_SAF_NOx:.2e}", "kg/year")
print("Annual SAF nvPM Number Emissions", f"{Annual_SAF_nvPM_number:.2e}", "particle/year")

# SAF calculations - Advanced 

Advanced_Annual_SAF_fuel_burn = annual_fuel_burn_advanced
Advanced_Annual_SAF_CO2 = 3.16 * annual_fuel_burn_advanced
Advanced_Annual_SAF_NOx = Advanced_annual_NOx_emissions * 0.95
Advanced_Annual_SAF_nvPM_number = advanced_annual_number_nvPM * 0.5

print("Advanced Annual SAF fuel burn", f"{Advanced_Annual_SAF_fuel_burn:.2e}", "kg/year")
print("Advanced Annual SAF CO2 Emissions", f"{Advanced_Annual_SAF_CO2:.2e}", "kg/year")
print("Advanced Annual SAF NOx Emissions", f"{Advanced_Annual_SAF_NOx:.2e}", "kg/year")
print("Advacned Annual SAF nvPM Number Emissions", f"{Advanced_Annual_SAF_nvPM_number:.2e}", "particles/year")

# Tutorial 2 - Atmospheric response to aircraft emissions
print("Tutorial 2")
# Dividing Emissions up along a track 
# using the great circle navigation approach

start = (LAX_latitude, LAX_longitude)
end = (JMK_latitude, JMK_longitude)
N = 10000

def calc_waypoints(start, end, N):

    lat1, lon1 = np.radians(start)
    lat2, lon2 = np.radians(end)

    dlon = lon2 - lon1
    central_angle = np.arccos(np.clip(np.sin(lat1)*np.sin(lat2) +np.cos(lat1)*np.cos(lat2)*np.cos(dlon), -1, 1))
    f = np.linspace(0, 1, N)

    a = np.sin((1-f)*central_angle) / np.sin(central_angle)
    b = np.sin(f*central_angle) / np.sin(central_angle)

    x1 = np.cos(lat1)*np.cos(lon1)
    y1 = np.cos(lat1)*np.sin(lon1)
    z1 = np.sin(lat1)

    x2 = np.cos(lat2)*np.cos(lon2)
    y2 = np.cos(lat2)*np.sin(lon2)
    z2 = np.sin(lat2)

    x = a*x1 + b*x2
    y = a*y1 + b*y2
    z = a*z1 + b*z2

    latitude = np.degrees(np.arctan2(z, np.sqrt(x**2 + y**2)))
    longitude = np.degrees(np.arctan2(y, x))

    waypoints = np.column_stack((latitude, longitude))

    return waypoints

LAX = (33.9425, -118.4081)
JMK = (37.4350, 27.4481)
waypoints = calc_waypoints(LAX, JMK, N)

#calculating burden

base_data = np.load(os.path.join(data_path, "GC_Output","base_data_v2.npz"))
long_data = np.load(os.path.join(data_path, "GC_Output","long_data_v2.npz"))

def calc_burden(vv, air, mol_mass):
    burden = np.sum(vv * air * (mol_mass/ 28.97))
    return burden 

base_O3 = base_data["mean_global_O3"]
long_O3 = long_data["mean_global_O3"]

base_burden = np.sum(base_O3, dtype=np.float64) #kg
long_burden = np.sum(long_O3, dtype=np.float64) #kg

change_in_burden = (long_burden - base_burden) / 1e9  #Tg

#print("Baseline ozone burden (kg):", base_burden)
#print("LONG ozone burden (kg):", long_burden)
#print("Change in ozone burden (Tg):", change_in_burden)

# calculating column density 

def calc_column(data, species):

    M_O3 = 0.048
    N_A = 6.02214076e23

    mass = data[species]
    area = data["cs_area"]

    column_mass = np.sum(mass, axis=0, dtype=np.float64)
    molecules = (column_mass / M_O3) * N_A
    column_density = molecules / (area * 1e4)

    return column_density

base_column = calc_column(base_data, "mean_global_O3")
long_column = calc_column(long_data, "mean_global_O3")
delta_column = long_column - base_column
#print(delta_column)

# Total Emissions 

ds = xr.open_dataset(os.path.join(data_path, "Emissions", "LONG.nc"))

def calc_area(lat, lon):
    
    R_earth = 6371000  # metres

    lat = np.asarray(lat)
    lon = np.asarray(lon)

    lat_upper = np.radians(lat + 0.5)
    lat_lower = np.radians(lat - 0.5)

    delta_lon = np.radians(1)

    A = R_earth**2 * delta_lon * ((np.sin(lat_upper)) -np.sin(lat_lower))
    area = np.repeat(A[:, None], len(lon), axis=1)
    return area

with xr.open_dataset(os.path.join(data_path, "Emissions","LONG.nc")) as ds:
    #NOx emissions are in kg/m2/s on 72 levels 
    nox_2d = np.sum(ds['nox'].values[0,...],axis=0)
    area = calc_area(ds['lat'],ds['lon'])

total_NOx = np.sum(nox_2d * area) * 365.25*24*3600
total_NOx_Gg = total_NOx / 1e6
area_emissions = calc_area(ds["lat"].values, ds["lon"].values)

#print("Total NOx (kg/year):", total_NOx)
#print("Total NOx (Gg/year):", total_NOx_Gg)

# Linear assumption 
reference_NOx = total_NOx
flights_per_year = 2 * 365
annual_NOx = flights_per_year * (NOx_cruise/1000)

scaling_factor = annual_NOx /reference_NOx
Advanced_scaling_factor = Advanced_annual_NOx_emissions/ reference_NOx
#print("Annual NOx emissions (kg/year):", annual_NOx)
#print("Scaling factor:"-, scaling_factor)
SAF_scaling_factor = Annual_SAF_NOx / reference_NOx
Advanced_SAF_scaling_factor = Advanced_Annual_SAF_NOx / reference_NOx

scaled_ozone_burden = change_in_burden * scaling_factor
Advanced_scaled_ozone_burden = change_in_burden * Advanced_scaling_factor
scaled_SAF_ozone_burden = change_in_burden * SAF_scaling_factor
Advanced_scaled_SAF_ozone_burden = change_in_burden * Advanced_SAF_scaling_factor
print("Global ozone change (Tg) =", f"{scaled_ozone_burden:.2e}")
print("Advanced Actual global ozone change (Tg) =", f"{Advanced_scaled_ozone_burden:.2e}")
print("Global ozone change with SAF (Tg) =", f"{scaled_SAF_ozone_burden:.2e}")
print("Advanced Actual global ozone change with SAF (Tg) =", f"{Advanced_scaled_SAF_ozone_burden:.2e}")
# Calculating the column amount

M_O3 = 0.048  # kg/mol
cs_area = base_data["cs_area"]

base_O3_mol = base_O3 / M_O3
long_O3_mol = long_O3 / M_O3

base_O3_mol_per_m2 = np.sum(base_O3_mol, axis=0) / cs_area
long_O3_mol_per_m2 = np.sum(long_O3_mol, axis=0) / cs_area

base_O3_du = base_O3_mol_per_m2 / 4.4615e-4
long_O3_du = long_O3_mol_per_m2 / 4.4615e-4
delta_column_DU = long_O3_du - base_O3_du

scaled_column_DU = delta_column_DU * scaling_factor
mean_column_DU = np.sum(scaled_column_DU * cs_area) / np.sum(cs_area)

mean_column_mDU = mean_column_DU * 1000

#print("Mean column ozone change (mDU):", mean_column_mDU)

# Change in surface ozone exposure and surface PM2.5 exposure

base_sfc_O3 = base_data["mean_sfc_O3"]
long_sfc_O3 = long_data["mean_sfc_O3"]

base_sfc_PM = base_data["mean_sfc_PM"]
long_sfc_PM = long_data["mean_sfc_PM"]

delta_sfc_O3 = long_sfc_O3 - base_sfc_O3

scaled_sfc_O3 = delta_sfc_O3 * scaling_factor
advanced_scaled_sfc_o3 = delta_sfc_O3 * Advanced_scaling_factor
scaled_SAF_sfc_O3 = delta_sfc_O3 * SAF_scaling_factor
scaled_advanced_SAF_sfc_O3 = delta_sfc_O3 * Advanced_SAF_scaling_factor

sfc_O3_ppbv = scaled_sfc_O3 * 1e9  # Convert mol/mol to ppbv
advanced_sfc_o3_ppbv = advanced_scaled_sfc_o3 * 1e9
SAF_sfc_O3_ppbv = scaled_SAF_sfc_O3 * 1e9
Advanced_SAF_sfc_O3_ppbv = scaled_advanced_SAF_sfc_O3 * 1e9

delta_sfc_PM = long_sfc_PM - base_sfc_PM

scaled_sfc_PM = delta_sfc_PM * scaling_factor
advanced_scaled_sfc_PM = delta_sfc_PM * Advanced_scaling_factor
scaled_SAF_sfc_PM = delta_sfc_PM * SAF_scaling_factor
advanced_scaled_SAF_sfc_PM = delta_sfc_PM * Advanced_SAF_scaling_factor

with xr.open_dataset(os.path.join(data_path, "GC_Output", "Population_2015_c48.nc")) as ds:
    population = ds["pop"].values[0, ...]

def calc_exposure(concentration, population): 
    mean_exposure_in_ppbv = np.sum(concentration*population) / np.sum(population)

    return mean_exposure_in_ppbv

O3_exposure = calc_exposure(sfc_O3_ppbv, population)
advanced_O3_exposure = calc_exposure(advanced_sfc_o3_ppbv, population)
SAF_O3_exposure = calc_exposure(SAF_sfc_O3_ppbv, population)
advanced_SAF_O3_exposure = calc_exposure(Advanced_SAF_sfc_O3_ppbv, population)

print("Change in surface ozone exposure in ppbv =", f"{O3_exposure:.2e}")
print("Advanced Method Change in surface ozone exposure in ppbv =", f"{advanced_O3_exposure:.2e}")
print("Change in surface ozone exposure in ppbv for SAF =", f"{SAF_O3_exposure:.2e}")
print("Advanced Method Change in surface ozone exposure in ppbv for SAF =", f"{advanced_SAF_O3_exposure:.2e}")

PM_exposure = calc_exposure(scaled_sfc_PM, population)  #mug/m3
Advanced_PM_exposure = calc_exposure(advanced_scaled_sfc_PM, population) 
SAF_PM_exposure = calc_exposure(scaled_SAF_sfc_PM, population) 
Advanced_SAF_PM_exposure = calc_exposure(advanced_scaled_SAF_sfc_PM, population) 

print("Change in surface PM2.5 exposure =", f"{PM_exposure * 1000:.2e}", "ng/m3")
print("Advanced Method Change in surface PM2.5 exposure =", f"{Advanced_PM_exposure * 1000:.2e}", "ng/m3")
print("Change in surface PM2.5 exposure for SAF =", f"{SAF_PM_exposure * 1000:.2e}", "ng/m3")
print("Advanced Method Change in surface PM2.5 exposure for SAF =", f"{Advanced_SAF_PM_exposure * 1000:.2e}", "ng/m3")

# Simplified calculations: RF
Total_annual_fuel_burned = fuel_burn_cruise * 2 *365
Total_annual_CO2 = 3.16 * Total_annual_fuel_burned
GWP_100_NOx = 34.7
Total_annual_NOx = GWP_100_NOx * annual_NOx # kg CO2e/year

CO2_climate_impact = Total_annual_CO2 / 1000
NOx_climate_impact = Total_annual_NOx / 1000

Advanced_CO2_climate_impact = Advanced_Annual_CO2_Emissions / 1000
Advanced_NOx_climate_impact = (Advanced_annual_NOx_emissions * GWP_100_NOx) / 1000

SAF_CO2_Climate_impact = Annual_SAF_CO2 / 1000 
SAF_NOx_Climate_impact = (Annual_SAF_NOx * GWP_100_NOx) / 1000

Advanced_SAF_CO2_Climate_Impact = Advanced_Annual_SAF_CO2 / 1000
Advanced_SAF_NOx_Climate_Impact = (Advanced_Annual_SAF_NOx * GWP_100_NOx) /1000 

print("Climate Impact of CO2 =", f"{CO2_climate_impact:.2e}", "tCO2e/year")
print("Climate Impact of NOx =", f"{NOx_climate_impact:.2e}", "tCO2e/year")
print("Advanced Climate Impact of CO2 =", f"{Advanced_CO2_climate_impact:.2e}", "tCO2e/year")
print("Advanced Climate Impact of NOx =", f"{Advanced_NOx_climate_impact:.2e}", "tCO2e/year")
print("Climate Impact of CO2 from SAF =", f"{SAF_CO2_Climate_impact:.2e}", "tCO2e/year")
print("Climate Impact of NOx from SAF =", f"{SAF_NOx_Climate_impact:.2e}", "tCO2e/year")
print("Advanced Climate Impact of CO2 from SAF =", f"{Advanced_SAF_CO2_Climate_Impact:.2e}", "tCO2e/year")
print("Advanced Climate Impact of NOx from SAF =", f"{Advanced_SAF_NOx_Climate_Impact:.2e}", "tCO2e/year")

# Tutorial 3 - Contrail Modelling 
print("Tutorial 3")

# Climate Impact due to contrails (tCO2 eq)
annual_ef_all_months = [] 
for month in range(1,13): 
    data = np.load(os.path.join(data_path, "QAEI_Contrails", f"LONG_{month:02d}.npz"))
    annual_ef_all_months.extend(data["ef"])

annual_ef_all_months = np.array(annual_ef_all_months)

# 2 flights per day
annual_ef_2flights_all_months = 2 * np.sum(annual_ef_all_months)
#print("Annual energy forcing = ", annual_ef_2flights_all_months, "J")

# Converting J to tCO2
ERF_over_RF = 0.42
AGWP_CO2_100 = 8.8e-14 #yr
A_earth = 5.1e14 #m2
seconds_per_year = 365 * 24 * 3600
contrail_energy_forcing_CO2 = (annual_ef_2flights_all_months * ERF_over_RF) / (AGWP_CO2_100 * A_earth * seconds_per_year)
contrail_energy_forcing_tCO2 = contrail_energy_forcing_CO2 / 1000
print("Contrail Climate Impact =", f"{contrail_energy_forcing_tCO2:.2e}", "tCO2e")

SAF_Contrail_energy_forcing_tCO2 = (((annual_ef_2flights_all_months*(1-0.448)) * ERF_over_RF)/(AGWP_CO2_100 * A_earth * seconds_per_year)) / 1000
print("SAF Contrail Climate Impact =", f"{SAF_Contrail_energy_forcing_tCO2:.2e}", "tCO2e")

print("Basic", f"{CO2_climate_impact+NOx_climate_impact+contrail_energy_forcing_tCO2:.2e}")
print("Advanced", f"{Advanced_CO2_climate_impact+Advanced_NOx_climate_impact+contrail_energy_forcing_tCO2:.2e}")
# Fraction of annual flights producing: 1. Net cooling contrail, 2. Net warming contrial
warming_flights = np.sum(annual_ef_all_months > 0)
cooling_flights = np.sum(annual_ef_all_months < 0)

total_flights = len(annual_ef_all_months)

net_cooling_contrail_percentage = (cooling_flights / total_flights) * 100
net_warming_contrail_percentage = (warming_flights / total_flights) * 100

print("fraction of flights producing a net cooling contrail =", f"{net_cooling_contrail_percentage:.2f}", "(%)")
print("fraction of flights producing a net warming contrail =", f"{net_warming_contrail_percentage:.2f}", "(%)")

# Tutorial 4 - Impact Quantification
print("Tutorial 4")

# from exposure to mortality: PM2.5
def pm25_to_morts(delta_pm):
    beta = np.log(1.01)
    population_30 = np.sum(population) * 0.65
    all_case_mortality_30 = 0.007
    mortalities = population_30 * all_case_mortality_30 * (np.exp(beta*delta_pm) -1)
    return mortalities

PM_mortalities = pm25_to_morts(PM_exposure)
Advanced_PM_mortalities = pm25_to_morts(Advanced_PM_exposure)
SAF_PM_mortalities = pm25_to_morts(SAF_PM_exposure)
Advanced_SAF_PM_mortalities = pm25_to_morts(Advanced_SAF_PM_exposure)
print("Annual PM2.5 mortalities =", f"{PM_mortalities:.2f}", "deaths/year")
print("Advanced Annual PM2.5 mortalities =", f"{Advanced_PM_mortalities:.2f}", "deaths/year")
print("Annual PM2.5 mortalities due to SAF =", f"{SAF_PM_mortalities:.2f}", "deaths/year")
print("Annual PM2.5 mortalities due to SAF Advanced Method =", f"{Advanced_SAF_PM_mortalities:.2f}", "deaths/year")

def o3_to_morts(delta_o3):
    beta = np.log(1.14)/10
    all_case_mortality = 490e-6
    total_population = np.sum(population) * 0.65
    mortalities = total_population * all_case_mortality * (np.exp(beta * delta_o3) - 1)
    return mortalities

o3_mortalities = o3_to_morts(O3_exposure)
Advanced_o3_mortalities = o3_to_morts(advanced_O3_exposure)
SAF_o3_mortalities = o3_to_morts(SAF_O3_exposure)
Advanced_SAF_o3_mortalities = o3_to_morts(advanced_SAF_O3_exposure)
print("Annual ozone mortalities =", f"{o3_mortalities:.2f}", "deaths/year")
print("Annual ozone mortalities Advanced Method =", f"{Advanced_o3_mortalities:.2f}", "deaths/year")
print("Annual ozone mortalities due to SAF =", f"{SAF_o3_mortalities:.2f}", "deaths/year")
print("Annual ozone mortalities due to SAF Advanced Method =", f"{Advanced_SAF_o3_mortalities:.2f}", "deaths/year")


def calc_us_vsl(year):
    V_US_2006 = 7.4e6
    GUSy_GUS2006 = 1.86
    Dy_D2006= 1.49
    epsilon_1 = 0.7
    V_USy = V_US_2006 * ((GUSy_GUS2006)**epsilon_1) * (Dy_D2006)
    return V_USy

VSL_2024 = calc_us_vsl(2024)
#print("VSL in 2024:", VSL_2024, "USD")

cost_of_o3 = VSL_2024 * o3_mortalities
cost_of_PM = VSL_2024 * PM_mortalities
cost_of_air_pollution = (cost_of_PM + cost_of_o3)

cost_of_o3_advanced = VSL_2024 * Advanced_o3_mortalities
cost_of_PM_advanced = VSL_2024 * Advanced_PM_mortalities
cost_of_air_pollution_advanced = (cost_of_o3_advanced + cost_of_PM_advanced)

cost_of_SAF_o3 = VSL_2024 * SAF_o3_mortalities
cost_of_SAF_PM = VSL_2024 * SAF_PM_mortalities
cost_of_air_pollution_SAF = (cost_of_SAF_o3 + cost_of_SAF_PM)

cost_of_SAF_o3_advanced = VSL_2024 * Advanced_SAF_o3_mortalities
cost_of_SAF_PM_advanced = VSL_2024 * Advanced_SAF_PM_mortalities
cost_of_air_pollution_SAF_advanced = (cost_of_SAF_o3_advanced + cost_of_SAF_PM_advanced)

print("Cost of ozone =", f"{cost_of_o3:.2e}", "USD/year")
print("Cost of PM =", f"{cost_of_PM:.2e}", "USD/year")
print("Cost of ozone advanced =", f"{cost_of_o3_advanced:.2e}", "USD/year")
print("Cost of PM advanced =", f"{cost_of_PM_advanced:.2e}", "USD/year")
print("Cost of ozone SAF =", f"{cost_of_SAF_o3:.2e}", "USD/year")
print("Cost of PM SAF =", f"{cost_of_SAF_PM:.2e}", "USD/year")
print("Cost of ozone SAF advanced =", f"{cost_of_SAF_o3_advanced:.2e}", "USD/year")
print("Cost of PM SAF advanced =", f"{cost_of_SAF_PM_advanced:.2e}", "USD/year")

# social cost of carbon (SCC)
SCC = 226
SAF_contrail_cost = SAF_Contrail_energy_forcing_tCO2 * SCC
contrail_cost = contrail_energy_forcing_tCO2 * SCC

CO2_cost = CO2_climate_impact * SCC
NOx_cost = NOx_climate_impact * SCC
cost_of_climate = CO2_cost + NOx_cost + contrail_cost

CO2_cost_advanced = Advanced_CO2_climate_impact * SCC
NOx_cost_advanced = Advanced_NOx_climate_impact * SCC
Advanced_cost_of_climate = CO2_cost_advanced + NOx_cost_advanced + contrail_cost

SAF_CO2_cost = SAF_CO2_Climate_impact * SCC
SAF_NOx_cost = SAF_NOx_Climate_impact * SCC
SAF_cost_of_climate = SAF_CO2_cost + SAF_NOx_cost + SAF_contrail_cost

Advanced_SAF_CO2_cost = Advanced_SAF_CO2_Climate_Impact * SCC
Advanced_SAF_NOx_cost = Advanced_SAF_NOx_Climate_Impact * SCC 
Advanced_SAF_cost_of_climate = SAF_contrail_cost + Advanced_SAF_CO2_cost + Advanced_SAF_NOx_cost

print("Contrail Cost =", f"{contrail_cost:.2e}", "USD/year")
print("CO2 cost =", f"{CO2_cost:.2e}", "USD/year")
print("NOx cost =", f"{NOx_cost:.2e}", "USD/year")
print("CO2 cost Advanced =", f"{CO2_cost_advanced:.2e}", "USD/year")
print("NOx cost Advanced =", f"{NOx_cost_advanced:.2e}", "USD/year")
print("CO2 cost SAF =", f"{SAF_CO2_cost:.2e}", "USD/year")
print("NOx cost SAF =", f"{SAF_NOx_cost:.2e}", "USD/year")
print("CO2 cost SAF Advanced =", f"{Advanced_SAF_CO2_cost:.2e}", "USD/year")
print("NOx cost SAF Advanced =", f"{Advanced_SAF_NOx_cost:.2e}", "USD/year")

print("Total Environmental Cost =", f"{cost_of_climate + cost_of_air_pollution:.2e}", "USD/year")
print("Total Environmental Cost Advanced =", f"{Advanced_cost_of_climate + cost_of_air_pollution_advanced:.2e}", "USD/year")
print("Total Environmental Cost due to SAF =", f"{SAF_cost_of_climate + cost_of_air_pollution_SAF:.2e}", "USD/year")
print("Total Environmental Cost due to SAF Advanced =", f"{Advanced_SAF_cost_of_climate + cost_of_air_pollution_SAF_advanced:.2e}", "USD/year")

# Total environemental cost per seat-km flown and percentage attributed to climate change
cost_per_seat = (cost_of_climate + cost_of_air_pollution) / (19* distance*365*2)
climate_percentage = ((cost_of_climate)/(cost_of_climate+cost_of_air_pollution)) *100

cost_per_seat_advanced = (Advanced_cost_of_climate + cost_of_air_pollution_advanced ) / (19* distance*365*2)
climate_percentage_advanced = ((Advanced_cost_of_climate)/(Advanced_cost_of_climate + cost_of_air_pollution_advanced )) * 100

SAF_cost_per_seat = (SAF_cost_of_climate + cost_of_air_pollution_SAF) / (19* distance*365*2)
SAF_climate_percentage = ((SAF_cost_of_climate)/(SAF_cost_of_climate+cost_of_air_pollution_SAF)) *100

Advanced_SAF_cost_per_seat = (Advanced_SAF_cost_of_climate + cost_of_air_pollution_SAF_advanced) / (19* distance*365*2)
Advanced_SAF_climate_percentage = ((Advanced_SAF_cost_of_climate)/(Advanced_SAF_cost_of_climate+cost_of_air_pollution_SAF_advanced)) *100

#print("Environmental Cost per seat-km flown =", f"{cost_per_seat:.2e}", "USD/ASK")
#print("Climate percentage =", f"{climate_percentage:.2f}", "%")

#print("Environmental Cost per seat-km flown Advanced =", f"{cost_per_seat_advanced:.2e}", "USD/ASK")
#print("Climate percentage Advanced =", f"{climate_percentage_advanced:.2f}", "%")

#print("Environmental Cost per seat-km flown due to SAF =", f"{SAF_cost_per_seat:.2e}", "USD/ASK")
#print("Climate percentage due to SAF =", f"{SAF_climate_percentage:.2f}", "%")

#print("Environmental Cost per seat-km flown due to SAF Advanced Method =", f"{Advanced_SAF_cost_per_seat:.2e}", "USD/ASK")
#print("Climate percentage due to SAF Advanced Method =", f"{Advanced_SAF_climate_percentage:.2f}", "%")

# Cost analysis 
# Basic
JET_A1_price = 0.79 #USD/kg 
SAF_price = JET_A1_price * 2 #USD/kg

JET_annual_fuel_cost = annual_fuel_burn * JET_A1_price
SAF_annual_fuel_cost = Annual_SAF_fuel_burn * SAF_price

combined_cost_of_fuel_environemnt_JETA1 = JET_annual_fuel_cost + cost_of_climate + cost_of_air_pollution
combined_cost_of_fuel_environment_SAF = SAF_annual_fuel_cost + SAF_cost_of_climate + cost_of_air_pollution_SAF

print("Annual Cost of JET fuel =", f"{JET_annual_fuel_cost:.2e}", "USD/year")
print("Annual Cost of SAF fuel =", f"{SAF_annual_fuel_cost:.2e}", "USD/year")
print("Combined Cost of fuel and Environment for JetA1 =", f"{combined_cost_of_fuel_environemnt_JETA1:.2e}", "USD/year")
print("Combined Cost of fuel and environment for SAF =", f"{combined_cost_of_fuel_environment_SAF:.2e}", "USD/year")

# Advanced 
JET_annual_fuel_cost_advanced = annual_fuel_burn_advanced * JET_A1_price
SAF_annual_fuel_cost_advanced = Advanced_Annual_SAF_fuel_burn * SAF_price

combined_cost_of_fuel_environemnt_JETA1_advanced = JET_annual_fuel_cost_advanced + Advanced_cost_of_climate + cost_of_air_pollution_advanced
combined_cost_of_fuel_environment_SAF_advanced = SAF_annual_fuel_cost_advanced + Advanced_SAF_cost_of_climate+ cost_of_air_pollution_SAF_advanced

print("Annual Cost of JET fuel Advanced =", f"{JET_annual_fuel_cost_advanced:.2e}", "USD/year")
print("Annual Cost of SAF fuel Advanced =", f"{SAF_annual_fuel_cost_advanced:.2e}", "USD/year")
print("Combined Cost of fuel and Environment for JetA1 Advanced =", f"{combined_cost_of_fuel_environemnt_JETA1_advanced:.2e}", "USD/year")
print("Combined Cost of fuel and environment for SAF Advanced =", f"{combined_cost_of_fuel_environment_SAF_advanced:.2e}", "USD/year")

# Basic Results Output
with open("Results_Basic/numerical.dat", "w") as file:
    print("Basic Method - Jet A1\n", file=file)
    print("Annual Fuel Burn =", f"{annual_fuel_burn:.2e}", "kg/year", file=file)
    print("Annual NOx Emissions =", f"{annual_NOx:.2e}", "kg/year", file=file)
    print("Annual CO2 Emissions =", f"{annual_CO2:.2e}", "kg/year", file=file)
    print("Annual nvPM number Emissions =", f"{annual_nvPM_number_basic:.2e}", "particles/year", file=file)
    print("Global ozone change (Tg) =", f"{scaled_ozone_burden:.2e}", file=file)
    print("Annual PM2.5 mortalities =", f"{PM_mortalities:.2f}", "deaths/year", file=file)
    print("Annual ozone mortalities =", f"{o3_mortalities:.2f}", "deaths/year", file=file)
    print("Total Annual worldwide mortalities =", f"{o3_mortalities+PM_mortalities:.2f}", "deaths/year", file=file)
    print("Climate Impact of CO2 =", f"{CO2_climate_impact:.2e}", "tCO2e/year", file=file)
    print("Climate Impact of NOx =", f"{NOx_climate_impact:.2e}", "tCO2e/year", file=file)
    print("Contrail Climate Impact =", f"{contrail_energy_forcing_tCO2:.2e}", "tCO2e", file=file)
    print("fraction of flights producing a net cooling contrail =", f"{net_cooling_contrail_percentage:.2f}", "(%)", file=file)
    print("fraction of flights producing a net warming contrail =", f"{net_warming_contrail_percentage:.2f}", "(%)", file=file)
    print("Cost of ozone =", f"{cost_of_o3:.2e}", "USD/year", file=file)
    print("Cost of PM =", f"{cost_of_PM:.2e}", "USD/year", file=file)
    print("Contrail Cost =", f"{contrail_cost:.2e}", "USD/year", file=file)
    print("CO2 cost =", f"{CO2_cost:.2e}", "USD/year", file=file)
    print("NOx cost =", f"{NOx_cost:.2e}", "USD/year", file=file)
    print("Total Environmental Cost =", f"{cost_of_climate + cost_of_air_pollution:.2e}", "USD/year", file=file)
    print("", file=file)
    print("Basic Method - SAF\n", file=file)
    print("Annual SAF fuel burn", f"{Annual_SAF_fuel_burn:.2e}", "kg/year", file=file)
    print("Annual SAF CO2 Emissions", f"{Annual_SAF_CO2:.2e}", "kg/year", file=file)
    print("Annual SAF NOx Emissions", f"{Annual_SAF_NOx:.2e}", "kg/year", file=file)
    print("Annual SAF nvPM Number Emissions", f"{Annual_SAF_nvPM_number:.2e}", "particle/year", file=file)
    print("Global ozone change with SAF (Tg) =", f"{scaled_SAF_ozone_burden:.2e}", file=file)
    print("Annual ozone mortalities SAF =", f"{SAF_o3_mortalities:.2f}", "deaths/year", file=file)
    print("Annual PM2.5 mortalities SAF =", f"{SAF_PM_mortalities:.2f}", "deaths/year", file=file)
    print("Total Annual worldwide mortalities SAF =", f"{SAF_o3_mortalities+SAF_PM_mortalities:.2f}", "deaths/year", file=file)
    print("Climate Impact of CO2 from SAF =", f"{SAF_CO2_Climate_impact:.2e}", "tCO2e/year", file=file)
    print("Climate Impact of NOx from SAF =", f"{SAF_NOx_Climate_impact:.2e}", "tCO2e/year", file=file)
    print("SAF Contrail Climate Impact =", f"{SAF_Contrail_energy_forcing_tCO2:.2e}", "tCO2e", file=file)
    print("fraction of flights producing a net cooling contrail =", f"{net_cooling_contrail_percentage:.2f}", "(%)", file=file)
    print("fraction of flights producing a net warming contrail =", f"{net_warming_contrail_percentage:.2f}", "(%)", file=file)
    print("Cost of ozone SAF =", f"{cost_of_SAF_o3:.2e}", "USD/year", file=file)
    print("Cost of PM SAF =", f"{cost_of_SAF_PM:.2e}", "USD/year", file=file)
    print("CO2 cost SAF =", f"{SAF_CO2_cost:.2e}", "USD/year", file=file)
    print("NOx cost SAF =", f"{SAF_NOx_cost:.2e}", "USD/year", file=file)
    print("SAF Contrail Cost =", f"{SAF_contrail_cost:.2e}", "USD/year", file=file)
    print("Total Environmental Cost due to SAF =", f"{SAF_cost_of_climate + cost_of_air_pollution_SAF:.2e}", "USD/year", file=file)

with open("Results_Advanced/numerical.dat", "w") as file:
    print("Advanced Method - Jet A1\n", file=file)
    print("Advanced annual fuel burn =", f"{annual_fuel_burn_advanced:.2e}", "kg/year", file=file)
    print("Advanced Annual CO2 Emissions =", f"{Advanced_Annual_CO2_Emissions:.2e}", "kg/year", file=file)
    print("Advanced Annual NOx Emissions =", f"{Advanced_annual_NOx_emissions:.2e}", "kg/year", file=file)
    print("Advanced Annual nvPM number Emissions =", f"{advanced_annual_number_nvPM:.2e}", "particles/year", file=file)
    print("Advanced Global ozone change (Tg) =", f"{Advanced_scaled_ozone_burden:.2e}", file=file)
    print("Annual ozone mortalities Advanced Method =", f"{Advanced_o3_mortalities:.2f}", "deaths/year", file=file)
    print("Advanced Annual PM2.5 mortalities =", f"{Advanced_PM_mortalities:.2f}", "deaths/year", file=file)
    print("Total Annual worldwide mortalities Advanced Method =", f"{Advanced_PM_mortalities+Advanced_o3_mortalities:.2f}", "deaths/year", file=file)
    print("Advanced Climate Impact of CO2 =", f"{Advanced_CO2_climate_impact:.2e}", "tCO2e/year", file=file)
    print("Advanced Climate Impact of NOx =", f"{Advanced_NOx_climate_impact:.2e}", "tCO2e/year", file=file)
    print("Contrail Climate Impact =", f"{contrail_energy_forcing_tCO2:.2e}", "tCO2e", file=file)
    print("fraction of flights producing a net cooling contrail =", f"{net_cooling_contrail_percentage:.2f}", "(%)", file=file)
    print("fraction of flights producing a net warming contrail =", f"{net_warming_contrail_percentage:.2f}", "(%)", file=file)
    print("Cost of ozone advanced =", f"{cost_of_o3_advanced:.2e}", "USD/year", file=file)
    print("Cost of PM advanced =", f"{cost_of_PM_advanced:.2e}", "USD/year", file=file)
    print("CO2 cost Advanced =", f"{CO2_cost_advanced:.2e}", "USD/year", file=file)
    print("NOx cost Advanced =", f"{NOx_cost_advanced:.2e}", "USD/year", file=file)
    print("Contrail Cost =", f"{contrail_cost:.2e}", "USD/year", file=file)
    print("Total Environmental Cost Advanced =", f"{Advanced_cost_of_climate + cost_of_air_pollution_advanced:.2e}", "USD/year", file=file)
    print("", file=file)
    print("Advanced Method - SAF\n", file=file)
    print("Advanced Annual SAF fuel burn", f"{Advanced_Annual_SAF_fuel_burn:.2e}", "kg/year", file=file)
    print("Advanced Annual SAF CO2 Emissions", f"{Advanced_Annual_SAF_CO2:.2e}", "kg/year", file=file)
    print("Advanced Annual SAF NOx Emissions", f"{Advanced_Annual_SAF_NOx:.2e}", "kg/year", file=file)
    print("Advacned Annual SAF nvPM Number Emissions", f"{Advanced_Annual_SAF_nvPM_number:.2e}", "particles/year", file=file)
    print("Advanced Global ozone change SAF (Tg) =", f"{Advanced_scaled_SAF_ozone_burden:.2e}", file=file)
    print("Annual ozone mortalities Advanced Method =", f"{Advanced_o3_mortalities:.2f}", "deaths/year", file=file)
    print("Annual ozone mortalities due to SAF Advanced Method =", f"{Advanced_SAF_o3_mortalities:.2f}", "deaths/year", file=file)
    print("Annual PM2.5 mortalities due to SAF Advanced Method =", f"{Advanced_SAF_PM_mortalities:.2f}", "deaths/year", file=file)
    print("Total Annual worldwide mortalities SAF Advanced Method =", f"{Advanced_SAF_o3_mortalities+Advanced_SAF_PM_mortalities:.2f}", "deaths/year", file=file)
    print("Advanced Climate Impact of CO2 from SAF =", f"{Advanced_SAF_CO2_Climate_Impact:.2e}", "tCO2e/year", file=file)
    print("Advanced Climate Impact of NOx from SAF =", f"{Advanced_SAF_NOx_Climate_Impact:.2e}", "tCO2e/year", file=file)
    print("SAF Contrail Climate Impact =", f"{SAF_Contrail_energy_forcing_tCO2:.2e}", "tCO2e", file=file)
    print("fraction of flights producing a net cooling contrail =", f"{net_cooling_contrail_percentage:.2f}", "(%)", file=file)
    print("fraction of flights producing a net warming contrail =", f"{net_warming_contrail_percentage:.2f}", "(%)", file=file)
    print("Cost of ozone SAF advanced =", f"{cost_of_SAF_o3_advanced:.2e}", "USD/year", file=file)
    print("Cost of PM SAF advanced =", f"{cost_of_SAF_PM_advanced:.2e}", "USD/year", file=file)
    print("CO2 cost SAF Advanced =", f"{Advanced_SAF_CO2_cost:.2e}", "USD/year", file=file)
    print("NOx cost SAF Advanced =", f"{Advanced_SAF_NOx_cost:.2e}", "USD/year", file=file)
    print("SAF Contrail Cost =", f"{SAF_contrail_cost:.2e}", "USD/year", file=file)
    print("Total Environmental Cost due to SAF Advanced =", f"{Advanced_SAF_cost_of_climate + cost_of_air_pollution_SAF_advanced:.2e}", "USD/year", file=file)


# Image Generation

# ozone.png
# PM.png

import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs

def plot_sfc_cs(grid_data,plot_data,label: str = 'Data'):
 # grid_data should be an xarray dataset, and can be created by running
 # grid_data = xr.open_dataset('GC_Output/c48_grid.nc')
 # plot_data must have dimensions [6, N, N] where N is the resolution of
 # the cubed-sphere grid (usually 48, a.k.a. a C48 grid)
 # label is optional
    cs_lons = grid_data['lon'].values
    cs_lats = grid_data['lat'].values
 # Generate a set of axes using a geographical projection
    f, ax = plt.subplots(1,1,figsize=(8,8),subplot_kw={'projection': ccrs.PlateCarree()})
 # Prepare to store the result of plotting each of the six faces
    im_vec = []
    clim = [np.inf,-np.inf]
 # Iterate over the six faces
    for i_f in range(6):
 # Plot just the data on this face, using this face's lat/lon data
        im = ax.pcolormesh(cs_lons[i_f,...],cs_lats[i_f,...],plot_data[i_f,...], transform=ccrs.PlateCarree(), cmap='RdBu_r')
        im_vec.append(im)
 # If necessary, expand the color bar limits based on what was on this face
        im_clim = im.get_clim()
        clim[0] = min(clim[0],im_clim[0])
        clim[1] = max(clim[1],im_clim[1])
 # Make the color limits symmetrical
    clim = np.array([-1,1]) * np.max(np.abs(clim))
 # Update the color limits (and colormap) on each of the six faces
    for im in im_vec:
        im.set_cmap('RdBu_r')
        im.set_clim(clim)
    cb = plt.colorbar(im,ax=ax,orientation='horizontal')
    cb.set_label(label)
    ax.coastlines()
    return f, ax, im_vec, cb

grid_data = xr.open_dataset(os.path.join(data_path, "GC_Output", "c48_grid.nc4"))
sfc_03_pptv = sfc_O3_ppbv * 1000
O3_max = np.max(np.abs(sfc_03_pptv))
f, ax, im_vec, cb = plot_sfc_cs(grid_data, sfc_03_pptv, 'Surface Ozone Change (pptv)')
for im in im_vec:
    im.set_clim(-O3_max, O3_max)
f.savefig('Ozone.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Basic/Ozone.png", dpi=300, bbox_inches="tight")

sfc_PM_ng = scaled_sfc_PM * 1000
PM_max = np.max(np.abs(sfc_PM_ng))
f, ax, im_vec, cb = plot_sfc_cs(grid_data, sfc_PM_ng, 'Surface PM$_{2.5}$ Change (ng/m$^3$)')
for im in im_vec:
    im.set_clim(-PM_max, PM_max)
f.savefig('PM.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Basic/PM.png", dpi=300, bbox_inches="tight")

grid_data = xr.open_dataset(os.path.join(data_path, "GC_Output", "c48_grid.nc4"))
advanced_sfc_03_pptv = advanced_sfc_o3_ppbv * 1000
f, ax, im_vec, cb = plot_sfc_cs(grid_data, advanced_sfc_03_pptv, 'Advance Surface Ozone Change (pptv)')
for im in im_vec:
    im.set_clim(-O3_max, O3_max)
f.savefig('OzoneAdvanced.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Advanced/OzoneAdvanced.png", dpi=300, bbox_inches="tight")

advanced_sfc_PM_ng = advanced_scaled_sfc_PM * 1000
f, ax, im_vec, cb = plot_sfc_cs(grid_data, advanced_sfc_PM_ng, 'Advance Surface PM$_{2.5}$ Change (ng/m$^3$)')
for im in im_vec:
    im.set_clim(-PM_max, PM_max)
f.savefig('PMAdvanced.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Advanced/PMAdvanced.png", dpi=300, bbox_inches="tight")

# SAF

grid_data = xr.open_dataset(os.path.join(data_path, "GC_Output", "c48_grid.nc4"))
SAF_sfc_03_pptv = SAF_sfc_O3_ppbv  * 1000
f, ax, im_vec, cb = plot_sfc_cs(grid_data, SAF_sfc_03_pptv, 'Surface Ozone Change SAF (pptv)')
for im in im_vec:
    im.set_clim(-O3_max, O3_max)
f.savefig('SAFOzone.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Basic/OzoneSAF.png", dpi=300, bbox_inches="tight")

SAF_sfc_PM_ng = scaled_SAF_sfc_PM  * 1000
f, ax, im_vec, cb = plot_sfc_cs(grid_data, SAF_sfc_PM_ng, 'Surface PM$_{2.5}$ Change SAF (ng/m$^3$)')
for im in im_vec:
    im.set_clim(-PM_max, PM_max)
f.savefig('SAFPM.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Basic/PMSAF.png", dpi=300, bbox_inches="tight")

grid_data = xr.open_dataset(os.path.join(data_path, "GC_Output", "c48_grid.nc4"))
SAF_advanced_sfc_03_pptv = Advanced_SAF_sfc_O3_ppbv * 1000
f, ax, im_vec, cb = plot_sfc_cs(grid_data, SAF_advanced_sfc_03_pptv, 'Advance Surface Ozone Change SAF (pptv)')
for im in im_vec:
    im.set_clim(-O3_max, O3_max)
f.savefig('SAFOzoneAdvanced.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Advanced/OzoneAdvancedSAF.png", dpi=300, bbox_inches="tight")

SAF_advanced_sfc_PM_ng = advanced_scaled_SAF_sfc_PM * 1000
f, ax, im_vec, cb = plot_sfc_cs(grid_data, SAF_advanced_sfc_PM_ng, 'Advance Surface PM$_{2.5}$ Change SAF (ng/m$^3$)')
for im in im_vec:
    im.set_clim(-PM_max, PM_max)
f.savefig('SAFPMAdvanced.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Advanced/PMAdvancedSAF.png", dpi=300, bbox_inches="tight")
plt.show()

# fuelburn.png
fuel_per_waypoint = annual_fuel_burn / len(waypoints)
fuel_per_waypoint_advanced = annual_fuel_burn_advanced /len(waypoints)

lat_edges = np.arange(-90, 91, 1)
lon_edges = np.arange(-180, 181, 1)

lat_centres = np.arange(-89.5, 90, 1)
lon_centres = np.arange(-179.5, 180, 1)

fuel_grid = np.zeros((180, 360))
fuel_grid_advanced = np.zeros((180, 360))
for point in waypoints:
    lat = point[0]
    lon = point[1]

    lon = (lon + 180) % 360 - 180
    i_lat = int(np.floor(lat+90))
    i_lon = int(np.floor(lon+180))
    fuel_grid[i_lat, i_lon] += fuel_per_waypoint
    fuel_grid_advanced[i_lat, i_lon] += fuel_per_waypoint_advanced

area = calc_area(lat_centres, lon_centres)
area_in_km2 = area / 1e6
fuel_grid_in_kgkm2 = fuel_grid / area_in_km2
fuel_grid_advanced_in_kgkm2 = fuel_grid_advanced / area_in_km2

vmin_fuel = 0
vmax_fuel = np.max(fuel_grid_in_kgkm2)


f, ax = plt.subplots(1, 1, figsize=(8,8), subplot_kw={'projection': ccrs.PlateCarree()})
im = ax.pcolormesh(lon_edges, lat_edges, fuel_grid_in_kgkm2, transform=ccrs.PlateCarree(), cmap='YlOrRd', vmin= vmin_fuel, vmax=vmax_fuel)
ax.coastlines()
ax.set_global()

cb = plt.colorbar(im, ax=ax, orientation='horizontal')
cb.set_label('Annual fuel burn (kg/km$^2$)')

f.savefig('Fuelburn.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Basic/Fuelburn.png", dpi=300, bbox_inches="tight")
f.savefig("Results_Basic/FuelburnSAF.png", dpi=300, bbox_inches="tight")

# advance 

f, ax = plt.subplots(1, 1, figsize=(8,8), subplot_kw={'projection': ccrs.PlateCarree()})
im = ax.pcolormesh(lon_edges, lat_edges, fuel_grid_advanced_in_kgkm2, transform=ccrs.PlateCarree(), cmap='YlOrRd', vmin= vmin_fuel, vmax=vmax_fuel)

ax.coastlines()
ax.set_global()

cb = plt.colorbar(im, ax=ax, orientation='horizontal')
cb.set_label('Advance Annual fuel burn (kg/km$^2$)')

f.savefig('Advance_Fuelburn.png', dpi=300, bbox_inches='tight')
f.savefig("Results_Advanced/AdvanceFuelburn.png", dpi=300, bbox_inches="tight")
f.savefig("Results_Advanced/AdvanceFuelburnSAF.png", dpi=300, bbox_inches="tight")

plt.show()
