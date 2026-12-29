#define _USE_MATH_DEFINES
#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <random>
#define M_crit 0.8
#define M_sup 1.2
#define K_p 1.5
#define a_max1 0.05
#define a_max2 0.1
#define N_runs 1000
using namespace std;
/*
=== State Variables ===
x       = Downrange distance (m)
y       = Altitude (m)
v       = Velocity magnitude (m/s)
m       = Instantaneous mass (kg)
gamma   = Flight-path angle measured from horizontal (rad)
alpha   = Angle of attack (rad)

=== Propulsion & Aerodynamic Variables ===
T       = Thrust (N)
Isp     = Specific impulse (s)
v_e     = Effective exhaust velocity (m/s)
m_e     = Expelled propellant mass (kg)
D(y,v)  = Aerodynamic drag (N)
L(y,v)  = Aerodynamic lift (N)
C_d(M)  = Drag coefficient (unitless, Mach-dependent)
C_L     = Lift coefficient (unitless)
A       = Reference cross-sectional area (m^2)
q       = Dynamic pressure (Pa)

=== Atmospheric & Gravitational Variables ===
g(y)    = Gravitational acceleration (m/s^2)
rho(y)  = Atmospheric density (kg/m^3)
T(y)    = Atmospheric temperature (K)
a(y)    = Local speed of sound (m/s)
M       = Mach number (unitless)

=== Physical Constants ===
g_0     = Standard gravity at sea level (m/s^2)
R_E     = Mean Earth radius (m)
M_E     = Mass of Earth (kg)
mu      = Standard gravitational parameter, G * M_E (m^3/s^2)
rho_0   = Sea-level atmospheric density (kg/m^3)
H       = Atmospheric scale height (m)
k_adiab = Ratio of specific heats for air (unitless, ~1.4)
R_air   = Specific gas constant for air (J/(kg*K))

=== Environment & Aerodynamics ===
g(y)    = g_0 * (R_E / (R_E + y))^2
rho(y)  = rho_0 * exp(-y / H)
a(y)    = sqrt(k_adiab * R_air * T(y))
M       = |v| / a(y)
q       = 0.5 * rho(y) * v^2
C_L = C_La * alpha
D(y,v)  = q * C_d(M) * A
L(y,v)  = q * C_L * A

=== 2D Equations of Motion ===
dx/dt     = v * cos(gamma) * (R_E / (R_E + y))
dy/dt     = v * sin(gamma)
dv/dt     = (T * cos(alpha) - D(y,v)) / m - g(y) * sin(gamma)
dm/dt     = -T / (Isp * g_0) = -T / v_e
dgamma/dt = (T * sin(alpha) + L(y,v)) / (m * v) - (g(y) / v - v / (R_E + y)) * cos(gamma)

=== Guidance Law (Closed-Loop Stage 1) ===
gamma_target(y) = (pi / 2) * (1 - sqrt(y / y_turn))

=== Keplerian Orbital Elements (Post-Burnout) ===
r       = R_E + y
epsilon = (v^2 / 2) - (mu / r)                   Specific orbital energy (J/kg)
h       = r * v * cos(gamma)                     Specific angular momentum (m^2/s)
a_orb   = -mu / (2 * epsilon)                    Semi-major axis (m)
e       = sqrt(1 + (2 * epsilon * h^2) / mu^2)   Eccentricity (unitless)
y_p     = a_orb * (1 - e) - R_E                  Perigee altitude (m)
y_a     = a_orb * (1 + e) - R_E                  Apogee altitude (m)
*/
enum currentStage {
    stage1,
    stage2
};

enum phase {
    VERTICAL_RISE,
    GRAVITY_TURN,
    STAGE1_MECO_COAST,
    STAGE2_BURN,
    ORBIT_COAST
};

// ---------- Struct zone -------------
struct planet {
    const double R_E = 6371000;
    const double g_0 = 9.80665;
    const double H = 8500;
    const double Rho_0 = 1.225;
    const double Gamma = 1.4;
    const double R_air = 287.05;
};

struct derivative {
    double dx = 0;
    double dy = 0;
    double dv = 0;
    double dm = 0;
    double dAngle = 0;
};

struct stage {
    double dryMass = 0;
    double propMass = 0;
    double thrust = 0;
    double Isp = 0;
    double area = 0;
    double q_limit;
    bool throttleEnabled = true;
    double payload = 0;
    double Cd_0 = 0.3;
    double Cd_friction = 0.2;
    double C_La = 2;
    double k_i = 0.2;
    double minThrottle = 0.6;
};

struct state {
    double x = 0;
    double y = 0;
    double v = 0;
    double m = 0;
    double angle = M_PI/2;  //Vertical start
};

struct telemetry {
    double q = 0;
    double Drag = 0;
    double g_y = 0;
    double Rho_y = 0;
    double Temp_y = 0;
    double speed_sound = 0;
    double M = 0;
    double Cd = 0;
    double throttle = 1;
    double alpha = 0;
    double lift = 0;
};

struct simPerturb {
    double pitchKick = 0;
    double thrust1Scale = 1;
    double thrust2Scale = 1;
    double isp1Scale = 1;
    double isp2Scale = 1;
    double rhoScale = 1;
    double cdScale = 1;
    double y_turn = 0;
    bool closedLoopStage1 = false; // false = open-loop pitchKick, true = closed-loop + lift
};

struct simResults {
    double y_apogee = 0;
    double y_perigee = 0;
    double eccentricity = -1;
    double burnout_v = 0;
    double burnout_y = 0;
    double max_q = 0;
    double fuelRemaining = 0;
    double flightTime = 0;
    bool reachedOrbit = false;
};

struct stats {
    double mean = 0;
    double stdDeviation = 0;
};


// ---------- Calculate mean and standard deviation for a given struct member ------------------
stats statCalc (const vector<simResults>& results, const double simResults::* member) {
    stats Stats;
    for (int i = 0; i < N_runs;i++) {
        Stats.mean += results[i].*member;
    }
    Stats.mean /= N_runs;

    for (int i = 0; i < N_runs;i++) {
        Stats.stdDeviation += pow((results[i].*member - Stats.mean),2);
    }
    Stats.stdDeviation = sqrt(Stats.stdDeviation / (N_runs - 1));
    
    return Stats;
}

// ------------- Mass at which the stage changes(fuel of current stage runs out) --------------
double minMass(const vector<stage>& rocket, const currentStage& currentStage) {
    double min_Mass = -rocket[currentStage].propMass;

    for (int i = currentStage; i < rocket.size();i++) {
        min_Mass += rocket[i].dryMass + rocket[i].propMass + rocket[i].payload;
    }

    return min_Mass;
}

// ------------- Calculates non differential data (used for telemetry) -----------------
telemetry calcTelemetry(const state& s, const vector<stage>& rocket, const planet& planet, const currentStage& currentStage, const simPerturb& p) {
    telemetry telemetry;


    // --- Handling temperature as piecewise function
    if (s.y < 11000) {
        telemetry.Temp_y = -0.0065 * s.y + 288.15;
    }
    else if (s.y < 20000) {
        telemetry.Temp_y = 216.65;
    }
    else if (s.y < 32000) {
        telemetry.Temp_y = 0.001 * (s.y - 20000) + 216.65;
    }
    else if (s.y < 47000) {
        telemetry.Temp_y = 0.0028 * (s.y - 32000) + 228.65;
    }
    else if (s.y < 51000) {
        telemetry.Temp_y = 270.65;
    }
    else if (s.y < 71000) {
        telemetry.Temp_y = -0.0028 * (s.y - 51000) + 270.65;
    }
    else if (s.y < 84850) {
        telemetry.Temp_y = -0.002 * (s.y - 71000) + 214.65;
    }
    else {
        telemetry.Temp_y = 186.95;
    }
    telemetry.speed_sound = sqrt(planet.Gamma * planet.R_air * telemetry.Temp_y);
    telemetry.M = abs(s.v) / telemetry.speed_sound;

    // --------- Alpha ---------
    if (p.closedLoopStage1 && currentStage == stage1 && s.y > 500 && rocket[currentStage].thrust != 0) {
        double targetAngle =(s.y < p.y_turn) ? (M_PI / 2) * (1 - sqrt(s.y / p.y_turn)) : 0;
        telemetry.alpha = -K_p * (s.angle - targetAngle);
        if (telemetry.alpha > a_max1) telemetry.alpha = a_max1;
        else if (telemetry.alpha < -a_max1) telemetry.alpha = -a_max1;
    }
    else if (currentStage == stage2) {
        if (s.angle < 0.01) {
            telemetry.alpha = -K_p * (s.angle - 0.01);
            if (telemetry.alpha > a_max2) {
                telemetry.alpha = a_max2;
            }
        }
        else if (s.angle > 0.5) {
            telemetry.alpha = -K_p * (s.angle - 0.5);
            if (telemetry.alpha < -a_max2) {
                telemetry.alpha = -a_max2;
            }
        }
    }
    else telemetry.alpha = 0;
    
    // ------ Cd calculating -----
    if (telemetry.M < M_crit) {
        telemetry.Cd = rocket[currentStage].Cd_0 / sqrt(1 - pow(telemetry.M, 2));
    }
    else if (telemetry.M <= 1.05) {
        telemetry.Cd = rocket[currentStage].Cd_0 * ((telemetry.M - 1.05) * (2 - 1 / sqrt(1 - M_crit * M_crit)) / (1.05 - M_crit) + 2);
    }
    else if (telemetry.M <= M_sup) {
        telemetry.Cd = (telemetry.M - 1.05) * (2 * rocket[currentStage].Cd_0 - (rocket[currentStage].Cd_friction + 0.25 / sqrt(M_sup * M_sup - 1))) / (1.05 - M_sup) + 2 * rocket[currentStage].Cd_0;
    }
    else {
        telemetry.Cd = rocket[currentStage].Cd_friction + 0.25 / sqrt(pow(telemetry.M, 2) - 1);
    }

    double C_L = rocket[currentStage].C_La * telemetry.alpha;       //Coefficients for drag and lift
    telemetry.Cd += rocket[currentStage].k_i * C_L * C_L;   //Induced drag
    telemetry.Cd *= p.cdScale;

    // ------ Other calcs ------    
    telemetry.Rho_y = p.rhoScale * planet.Rho_0 * exp(-s.y / planet.H);             //Density dependant on height and planet conditions
    telemetry.q = 0.5 * telemetry.Rho_y * s.v * s.v;                                //Dynamic pressure dependant on density and velocity
    telemetry.g_y = planet.g_0 * pow(planet.R_E / (planet.R_E + s.y), 2);           //Gravity dependant on height
    telemetry.Drag = telemetry.q * telemetry.Cd * rocket[currentStage].area;        //Drag dependant on dynamic pressure and rocket characteristics
    
    if (rocket[currentStage].throttleEnabled) { //Calculate throttle (percent of thrust used) based on dynamic pressure
        if (telemetry.q < 0.85 * rocket[currentStage].q_limit) {
            telemetry.throttle = 1;
        }
        else {
            double ratio = (telemetry.q - 0.85 * rocket[currentStage].q_limit) / (0.15 * rocket[currentStage].q_limit);
            telemetry.throttle = 1 - ratio * (1 - rocket[currentStage].minThrottle);
            if (telemetry.throttle < rocket[currentStage].minThrottle) {
                telemetry.throttle = rocket[currentStage].minThrottle;
            }
        }
    }

    telemetry.lift = telemetry.q * C_L * rocket[currentStage].area; //Lift

    return telemetry;
}

// ------------ Calculates the derivative at a point in time (state) ---------------
derivative evaluate(const state& s, const vector<stage>& rocket,const planet& planet, const currentStage& currentStage, const simPerturb& p) {
 
    derivative deriv;
    
    // ---- Calculations -----
    telemetry tele = calcTelemetry(s, rocket, planet, currentStage, p);
    double min_Mass = minMass(rocket, currentStage);
    double effectiveThrust = (s.m > min_Mass) ? rocket[currentStage].thrust * tele.throttle : 0;
    
    // ----- Derivatives -----    
    deriv.dy = s.v * sin(s.angle);                                                                                  //Speed
    deriv.dv = (effectiveThrust * cos(tele.alpha) - tele.Drag) / s.m - tele.g_y * sin(s.angle);                     //Acceleration depending on thrust, drag, mass and gravity
    deriv.dm = (s.m > min_Mass) ? - effectiveThrust / (rocket[currentStage].Isp * planet.g_0) : 0;                  //Mass loss depending on thrust and rocket efficiency
    deriv.dAngle = (s.v > 1.0) ? (effectiveThrust * sin(tele.alpha) + tele.lift) / (s.m * s.v) - (tele.g_y / s.v - s.v / (planet.R_E + s.y)) * cos(s.angle) : 0; //Change of angle depending on perpendicular forces and Earth curvature
    deriv.dx = (planet.R_E / (planet.R_E + s.y)) * s.v * cos(s.angle);                                              //Change in horizontal distance
    
    return deriv;
}

// ---------- Uses RK4 to calculate the expected state in the next dt seconds by averaging linear approximations -------------
state RK4step(const state& s, const vector<stage>& rocket,const planet& planet,const double dt, const currentStage& currentStage, const simPerturb& p) {
    
    derivative k1, k2, k3, k4;
    state temp;
    
    k1 = evaluate(s, rocket, planet, currentStage, p);   //Run RK4
    temp.x = s.x + 0.5 * dt * k1.dx;
    temp.y = s.y + 0.5 * dt * k1.dy;
    temp.v = s.v + 0.5 * dt * k1.dv;
    temp.m = s.m + 0.5 * dt * k1.dm;
    temp.angle = s.angle + 0.5 * dt * k1.dAngle;
    k2 = evaluate(temp, rocket, planet, currentStage, p);
    temp.x = s.x + 0.5 * dt * k2.dx;
    temp.y = s.y + 0.5 * dt * k2.dy;
    temp.v = s.v + 0.5 * dt * k2.dv;
    temp.m = s.m + 0.5 * dt * k2.dm;
    temp.angle = s.angle + 0.5 * dt * k2.dAngle;
    k3 = evaluate(temp, rocket, planet, currentStage, p);
    temp.x = s.x + dt * k3.dx;
    temp.y = s.y + dt * k3.dy;
    temp.v = s.v + dt * k3.dv;
    temp.m = s.m + dt * k3.dm;
    temp.angle = s.angle + dt * k3.dAngle;
    k4 = evaluate(temp, rocket, planet, currentStage, p);
    
    state nextState{                    //Final averaging
        s.x + (dt / 6.0) * (k1.dx + 2.0 * k2.dx + 2.0 * k3.dx + k4.dx),
        s.y + (dt / 6.0) * (k1.dy + 2.0 * k2.dy + 2.0 * k3.dy + k4.dy),
        s.v + (dt / 6.0) * (k1.dv + 2.0 * k2.dv + 2.0 * k3.dv + k4.dv),
        s.m + (dt / 6.0) * (k1.dm + 2.0 * k2.dm + 2.0 * k3.dm + k4.dm),
        s.angle + (dt / 6.0) * (k1.dAngle + 2.0 * k2.dAngle + 2.0 * k3.dAngle + k4.dAngle)
    };

    if ( nextState.m < minMass(rocket,currentStage) ) nextState.m = minMass(rocket,currentStage);       //Fix mass at drymass if fuel has ran out

    return nextState;
}

// -------- Simulation function ---------
simResults simulate(const simPerturb& p) {
    planet earth;
    state State;
    phase flightPhase = VERTICAL_RISE;
    vector<stage> Artemis = {
        { 2000,28000,p.thrust1Scale * 550000,p.isp1Scale * 290,3.14,35000,true },
        { 500,7300,p.thrust2Scale * 80000,p.isp2Scale * 345,3.14,0,false,200 }
    };
    currentStage currentStage = stage1;
    bool hasFuel = true;
    double timer = 0;
    double burnout_t = 0;
    double burnout_y = 0;
    double burnout_v = 0;
    double q_max = 0;
    double y_q_max = 0;
    double separationT = 0;
    double r;
    double mu;
    double v_circ = 20000;
    // ----- Initial state -----
    State.m = Artemis[stage1].dryMass + Artemis[stage2].dryMass + Artemis[stage1].propMass + Artemis[stage2].propMass + Artemis[stage2].payload;
    telemetry tele = calcTelemetry(State, Artemis, earth, currentStage, p);
    derivative dS = evaluate(State, Artemis, earth, currentStage, p);
    double min_Mass = minMass(Artemis, currentStage);
   
    // ----- Main sim loop -------
    while (true) {
        double dt = 0.05;
        // ---- event-driven step clamping ------
        double dm = Artemis[currentStage].thrust * tele.throttle / (Artemis[currentStage].Isp * earth.g_0);
        if (State.m > min_Mass + 1e-6 && dm != 0) {            //As long as there is fuel check if the time for the fuel burnout falls between a timestep and correct
            double burnoutTime = (State.m - min_Mass) / dm;
            if (burnoutTime < dt) {
                dt = burnoutTime;
            }
        }

        // --- Update State ---
        State = RK4step(State, Artemis, earth, dt, currentStage, p);

        // ----- Ending -----
        bool hasLanded = false;
        if ((State.y <= 0 && State.angle < 0) || (timer > 1 && State.v == 0 && State.y == 0)) {  //Trigger at landing or if it takes more than a second for takeoff
            State.y = 0;
            State.v = 0;
            hasLanded = true;
        }

        // --- Update telemetry data ----
        timer += dt;
        tele = calcTelemetry(State, Artemis, earth, currentStage, p);
        dS = evaluate(State, Artemis, earth, currentStage, p);
        if (tele.q > q_max) {   //Max Q data
            q_max = tele.q;
            y_q_max = State.y;
        }
        if (State.m <= min_Mass + 1e-6 && hasFuel == true && currentStage == Artemis.size() - 1) { //Burnout data
            burnout_t = timer;
            burnout_y = State.y;
            burnout_v = State.v;
            hasFuel = false;
        }
        if (flightPhase == STAGE2_BURN) { //Calculate v needed for circular orbit
            r = earth.R_E + State.y;
            mu = earth.g_0 * earth.R_E * earth.R_E;
            v_circ = sqrt(mu / r);
        }
        if ((State.m <= min_Mass + 1e-6 || (State.v >= v_circ)) && Artemis[currentStage].thrust != 0) {//Manage change of state
            Artemis[currentStage].thrust = 0;
            switch (currentStage) {
            case stage1:
                flightPhase = STAGE1_MECO_COAST;
                separationT = 3;
                break;
            case stage2:
                flightPhase = ORBIT_COAST;
                break;
            }
        }
        if (flightPhase == STAGE1_MECO_COAST) {
            separationT -= dt;
            if (separationT <= 0) {
                State.m -= Artemis[currentStage].dryMass;
                currentStage = static_cast<decltype(currentStage)>(currentStage + 1);
                min_Mass = minMass(Artemis, currentStage);
                flightPhase = STAGE2_BURN;
            }
        }
        if (flightPhase == VERTICAL_RISE && State.y >= 500) {
            if (!p.closedLoopStage1) {
                State.angle -= p.pitchKick;
            }
            flightPhase = GRAVITY_TURN;
        }

        //------ Ending -------
        if (hasLanded == true) break;
        if (flightPhase == ORBIT_COAST) break;
    }
    
    // --------- Keplerian Orbital Elements ------
    r = earth.R_E + State.y;
    mu = earth.g_0 * earth.R_E * earth.R_E;
    double epsilon = (State.v * State.v) / 2 - mu / r;
    double h = r * State.v * cos(State.angle);
    double a = -mu / (2 * epsilon);
    double e = sqrt(1 + (2 * epsilon * h * h) / (mu * mu));
    double y_a = a * (1 + e) - earth.R_E;
    double y_p = a * (1 - e) - earth.R_E;
    
    bool reachedOrbit = false;
    if (epsilon < 0 && y_p >= 160000) reachedOrbit = true;
    
    double fuelRemaining = State.m;
    for (int i = currentStage; i < Artemis.size(); i++) {//Generalized fuel calculator
        fuelRemaining -= Artemis[i].dryMass + Artemis[i].payload;
    }
    
    simResults result{
        y_a,
        y_p,
        e,
        burnout_v,
        burnout_y,
        q_max,
        fuelRemaining,
        timer,
        reachedOrbit
    };
    return result;
}

int main()
{
    random_device seed;
    mt19937 gen(seed());

    double optimalKick = 0;
    double maxFuel = -1;
    
    // ---- Optimize pitch kick for most fuel left -----
    for (double pitchKick = 0.005; pitchKick <= 0.05;pitchKick += 0.00005) {
        simPerturb angle{ pitchKick };
        simResults pitchResult = simulate(angle);

        if (pitchResult.max_q <= 35000 && pitchResult.y_perigee >= 180000 && pitchResult.fuelRemaining > maxFuel) {
                maxFuel = pitchResult.fuelRemaining;
                optimalKick = pitchKick;
        }
    }
        //Error
    if (maxFuel == -1) {
        cerr << "No pitch kick was found\n";
        return 1;
    }
    
    cout << "Optimal kick: " << optimalKick << " rad\n";
    
    // ---- Optimize turn height -----
    double optimalYTurn = 160000;
    maxFuel = -1;
    for (double yt = 100000; yt <= 250000; yt += 2000) {
        simPerturb perturbations{};
        perturbations.closedLoopStage1 = true;
        perturbations.y_turn = yt;

        simResults result = simulate(perturbations);
        if (result.max_q <= 35000 && result.y_perigee >= 180000 && result.fuelRemaining > maxFuel) {
            maxFuel = result.fuelRemaining;
            optimalYTurn = yt;
        }
    }
        //Error
    if (maxFuel == -1) {
        cerr << "No y_turn was found\n";
        return 1;
    }
    cout << "Optimal turn height: " << optimalYTurn << "m\n";

    // ----- Generate random perturbations ------
    normal_distribution <double> thrustRand(1, 0.015); //Randoms' ranges
    normal_distribution <double> ispRand(1, 0.01);
    normal_distribution <double> rhoRand(1, 0.05);
    normal_distribution <double> cdRand(1, 0.03);
    normal_distribution <double> pitchRand(optimalKick, 0.002);
       
    vector<simPerturb> basePerturbs;
    basePerturbs.reserve(N_runs);
    for (int i = 0; i < N_runs; i++) {
        simPerturb p{
        pitchRand(gen),
        thrustRand(gen),
        thrustRand(gen),
        ispRand(gen),
        ispRand(gen),
        rhoRand(gen),
        cdRand(gen)
        };
        basePerturbs.push_back(p);
    }
    
    // --------- Montecarlo Simulation ----------
        // Open loop
    double openCounter = 0;
    vector<simResults> openResults;
    ofstream openFile("mc_openloop.csv");
    openFile << "y_apogee,y_perigee,fuelRemaining,Pitch Kick,First Stage Thrust,Second Stage Thrust,First Stage Isp,Second Stage Isp,Air Density,Drag Coefficient\n";
    
    for (int i = 0; i < N_runs; i++) {

        simPerturb perturbations = basePerturbs[i];
        perturbations.closedLoopStage1 = false;
        
        openResults.push_back(simulate(perturbations));//Add data to the list
        if (openResults[i].reachedOrbit) openCounter++;//Increase counter for successful run
        openFile << openResults[i].y_apogee/1000 << "," 
            << openResults[i].y_perigee/1000 << "," 
            << openResults[i].fuelRemaining << "," 
            << perturbations.pitchKick << ","
            << perturbations.thrust1Scale << ","
            << perturbations.thrust2Scale << ","
            << perturbations.isp1Scale << ","
            << perturbations.isp2Scale << ","
            << perturbations.rhoScale << ","
            << perturbations.cdScale << "\n";
    }
    openFile.close();
    cout << "Open-Loop Success: " << openCounter << "/" << N_runs << "\n";
    
        //closed loop
    double closeCounter = 0;
    vector<simResults> closeResults;
    ofstream closeFile("mc_closeloop.csv");
    closeFile << "y_apogee,y_perigee,fuelRemaining,Pitch Kick,First Stage Thrust,Second Stage Thrust,First Stage Isp,Second Stage Isp,Air Density,Drag Coefficient\n";

    for (int i = 0; i < N_runs; i++) {

        simPerturb perturbations = basePerturbs[i];
        perturbations.closedLoopStage1 = true;
        perturbations.y_turn = optimalYTurn;
        closeResults.push_back(simulate(perturbations));//Add data to the list
        if (closeResults[i].reachedOrbit) closeCounter++;//Increase counter for succesful run
        closeFile << closeResults[i].y_apogee / 1000 << ","
            << closeResults[i].y_perigee / 1000 << ","
            << closeResults[i].fuelRemaining << ","
            << perturbations.pitchKick << ","
            << perturbations.thrust1Scale << ","
            << perturbations.thrust2Scale << ","
            << perturbations.isp1Scale << ","
            << perturbations.isp2Scale << ","
            << perturbations.rhoScale << ","
            << perturbations.cdScale << "\n";
    }
    closeFile.close();
    cout << "Closed-Loop Success: " << closeCounter << "/" << N_runs << "\n";

    double openSuccess = openCounter * 100 / N_runs;
    double closeSuccess = closeCounter * 100 / N_runs;

    // -------- sample mean and standard deviation stats ---------
    auto printStats = [&](const string& label, const vector<simResults>& results, double successRate) {
        stats s_apogee = statCalc(results, &simResults::y_apogee);
        stats s_perigee = statCalc(results, &simResults::y_perigee);
        stats s_eccentricity = statCalc(results, &simResults::eccentricity);
        stats s_fuelRemaining = statCalc(results, &simResults::fuelRemaining);

        cout << "\n=== " << label << " ===\n";
        cout << "Percentage of Success: " << successRate << "%\n";
        cout << "Apogee [km].         mean: " << s_apogee.mean / 1000 << ",    std dev: " << s_apogee.stdDeviation / 1000 << "\n";
        cout << "Perigee [km].        mean: " << s_perigee.mean / 1000 << ",    std dev: " << s_perigee.stdDeviation / 1000 << "\n";
        cout << "Eccentricity.        mean: " << s_eccentricity.mean << ",    std dev: " << s_eccentricity.stdDeviation << "\n";
        cout << "Fuel remaining [kg]. mean: " << s_fuelRemaining.mean << ",    std dev: " << s_fuelRemaining.stdDeviation << "\n";
        };

    printStats("Open-Loop (Pitch Kick)", openResults, openSuccess);
    printStats("Closed-Loop + Lift", closeResults, closeSuccess);
    
    system("\"C:\\Users\\danie\\AppData\\Local\\Python\\pythoncore-3.15-64\\python.exe\" telemetry.py");
    return 0;
}