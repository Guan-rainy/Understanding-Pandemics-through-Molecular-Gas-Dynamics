#include <iostream>
#include <math.h>
#include <fstream> // File loading
//#include <graphics.h> // For drawing
#include <time.h>
#include <string>
#include <vector>
#include "myfunction.h" // Assumed to contain maze generation functions
#include <random>
#include <sstream>
#include <cstdio>
#include <algorithm>
#include <numeric>

using namespace std;
// This program aims to set up boundary conditions and collision handling.

// --- Constants ---
#define PI 3.14159265358979323846
#define MAX_PARTICLES_PER_CELL 1300000 // Max particles per cell
#define MAX_PARTICLES_TOTAL 1300000
#define MAX_CELLS 1
#define SCR_WIDTH 1000
#define SCR_HEIGHT 1000

// --- Global Simulation Statistics ---
double susceptibleCount;
double exposedCount;
double infectedCount;
double recoveredCount;
double deadCount;
double currentStep;
double numCollisionPairsToTest; // Replaces selectnum
double collisionPotential;
double energy;
double actualCollisionCount = 0; // Replaces testtt
double testt_unused = 0;

// --- Simulation Domain & Grid Parameters ---
int    CELL_COUNT_X = 1; // Number of cells in X direction
int    CELL_COUNT_Y = 1; // Number of cells in Y direction
int    TOTAL_CELLS = CELL_COUNT_X * CELL_COUNT_Y; // Total cells
double DOMAIN_MAX_X = 1000; // Max X (meters)
double DOMAIN_MAX_Y = 1000; // Max Y (meters)
int    maze = 0; // 0: no maze, 1: maze exists
int** mazeGrid; // Stores the maze layout
int    useRandomLocation = 0; // Whether to place people randomly

// --- Collision Model ---
int    collisionMode = 1; // 0: no collision, 1: collision

// --- Particle (Human) Average Properties ---
double Mass = 1; // Mass of each molecule
double diameter = 2;

double averageVelocity = 0.05787;


// --- Time & Statistics Parameters ---
double DT = 3600; // Timestep (1 second)
int Nstep = 2000000; // Total steps
int NSstep = 1; // Interval steps

// --- Disease Parameters ---
int    recovertime_default = 336;
int    incubation_default = 168;
double Sratio = 0.99; // Initial susceptible ratio
double Eratio = 0;
double Iratio = 0.01;
double Rratio = 0.0;
double Spotential = 1; // Initial virus potential

// --- Auto-Calculated Variables ---
double CELL_WIDTH = DOMAIN_MAX_X / CELL_COUNT_X;
double CELL_HEIGHT = DOMAIN_MAX_Y / CELL_COUNT_Y;
int    simulationScaleFactor = 1; // How many real people one particle represents
int    particleCount = 12300; // Actual number of simulated particles
double Sigma = diameter; // Collision cross-section
double sgcoeff = 10;
double maxSigmaV = sgcoeff * Sigma * averageVelocity * 1.415; // Max collision rate (for DSMC)

// --- Class Definitions ---

class Human {
public:
    double age;
    double mass;
    double velocity[2]; // X and Y velocity
    double diameter;
    double location_x;
    double location_y;
    int    cellID; // Cell index
    int    state; // 1:S, 2:E, 3:I, 4:R
    double recoveryPeriod;
    double incubationPeriod;
    double timeInState; // Time since entering current state
    double color;
    double radius = 1;
    int    score; // Number of people this human has infected
    int    generate; // Infection generation
    double viralLoad;
    double symptomSeverity;
    double today;
    double immunity;
    double peakViralLoad;
    double isHospitalized;
    double recoveredInHospital;
    vector<int>    nucleicAcidTests;
    vector<double> infectionLog_TimeInState; // Records 'timeInState' at the moment of infecting others
    vector<double> infectionLog_Intervals;
    vector<double> infectionLog_TimePoints;
    vector<double> collisionIntervals;
    vector<double> collisionTimePoints;
    double isFalsePositive; // Flag for false positive test

    double getSigma() {
        double A = diameter;
        return A;
    }
    void setState(int a) {
        state = a;
    }
};

vector<int> list; // List of active particle indices

class Virus {
public:
    double potential; // Infectivity
};

class Environment {
public:
    int block; // Lockdown status
    int month;
    int year;
    int day;
};

class Cell {
public:
    vector<int> particleIDs; // Indices of particles in this cell
    int    particleCount;
    double X_min;
    double X_max;
    double Y_min;
    double Y_max;
    double isObstacle; // 0: path, 1: obstacle
    double cdfcoll[4][4] = {}; // (Unused) Collision CDF
    double maxSigmaV; // Max collision rate (sigma*v)
};

class Line {
public:
    double x1;
    double y1;
    double x2;
    double y2;
};

// --- Utility Functions ---

// Checks if two line segments intersect
bool intersection(const Line& l1, const Line& l2)
{
    // Quick rejection test
    if ((l1.x1 > l1.x2 ? l1.x1 : l1.x2) < (l2.x1 < l2.x2 ? l2.x1 : l2.x2) ||
        (l1.y1 > l1.y2 ? l1.y1 : l1.y2) < (l2.y1 < l2.y2 ? l2.y1 : l2.y2) ||
        (l2.x1 > l2.x2 ? l2.x1 : l2.x2) < (l1.x1 < l1.x2 ? l1.x1 : l1.x2) ||
        (l2.y1 > l2.y2 ? l2.y1 : l2.y2) < (l1.y1 < l1.y2 ? l1.y1 : l1.y2))
    {
        return false;
    }
    // Straddle test
    if ((((l1.x1 - l2.x1) * (l2.y2 - l2.y1) - (l1.y1 - l2.y1) * (l2.x2 - l2.x1)) *
        ((l1.x2 - l2.x1) * (l2.y2 - l2.y1) - (l1.y2 - l2.y1) * (l2.x2 - l2.x1))) >= 0 &&
        (((l2.x1 - l1.x1) * (l1.y2 - l1.y1) - (l2.y1 - l1.y1) * (l1.x2 - l1.x1)) *
            ((l2.x2 - l1.x1) * (l1.y2 - l1.y1) - (l2.y2 - l1.y1) * (l1.x2 - l1.x1))) >= 0)
    {
        return false;
    }
    return true;
}

// Global temp lines for intersection checks (bad practice, but preserves original logic)
Line myline1;
Line myline2;
Line myline3;
Line myline4;
Line myline5;

// --- Global Objects ---
Human human[MAX_PARTICLES_TOTAL];
Virus virus;
Environment environment;
Cell cell[MAX_CELLS];

// Returns a random float [0, 1)
double getRandomFloat() {
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<float> dis(0, 1);
    return dis(gen);
};

// Returns a sample from a log-normal distribution
double getLognormalSample(double a, double b) {
    std::random_device rd;
    std::mt19937 gen(rd());
    std::lognormal_distribution<double> distribution(a, b);
    return distribution(gen);
}

// Updates the cell index for all particles
void updateCellIndex() {
    for (int i = 0; i < MAX_CELLS; i++) {
        cell[i].particleCount = 0;
        cell[i].particleIDs.clear();
    }
    for (int i = 0; i < list.size(); i++) {
        int numberxx = 0;
        int numberyy = 0;
        numberxx = ceil(human[list[i]].location_x / CELL_WIDTH);
        numberyy = ceil(human[list[i]].location_y / CELL_HEIGHT);
        if (numberxx == 0 && numberyy != 0) {
            human[list[i]].cellID = numberxx * CELL_COUNT_Y + numberyy - 1;
        }
        if (numberxx == 0 && numberyy == 0) {
            human[list[i]].cellID = numberxx * CELL_COUNT_Y + numberyy;
        }
        if (numberxx != 0 && numberyy == 0) {
            human[list[i]].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy;
        }
        if (numberxx != 0 && numberyy != 0) {
            human[list[i]].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy - 1;
        }
        cell[human[list[i]].cellID].particleIDs.push_back(list[i]);
        cell[human[list[i]].cellID].particleCount = cell[human[list[i]].cellID].particleCount + 1;
    }
}

// Generates the maze grid
void makeMaze() {
    if (maze == 1) { // Generate maze
        // These functions are assumed to be in "myfunction.h"
        // Init();
        // GenMaze();
        // mazeGrid = OutMaze();
    }
    else { // All paths are open
        mazeGrid = (int**)new int* [CELL_COUNT_X];
        for (int i = 0; i < CELL_COUNT_X; i++) {
            *(mazeGrid + i) = new int[CELL_COUNT_X];
        }
        for (int i = 0; i < CELL_COUNT_X; i++) {
            for (int j = 0; j < CELL_COUNT_X; j++) {
                mazeGrid[i][j] = 0;
            }
        }
    }
};

double baseInfectionProbability = 0.0045; // Replaces Plipili
// Calculates infection probability based on viral load
double calculateInfectionProbability(double viralLoad) {
    //double vp = (0.62 * viralLoad + 0.38 * symptom) * exp(-pow(distance, 2) / 25);
    double vp = baseInfectionProbability * viralLoad;
    return vp;
}

// --- Core Simulation Functions ---

void initializeConditions() {
    int k = 0;
    list.clear();
    makeMaze();
    for (int i = 0; i < CELL_COUNT_X; i++) {
        for (int j = 0; j < CELL_COUNT_Y; j++) {
            cell[k].isObstacle = 0;
            if (mazeGrid[i][j] == 1)
            {
                cell[k].isObstacle = 1; // Obstacle
            }
            cell[k].particleCount = 0;
            cell[k].X_min = i * CELL_WIDTH;
            cell[k].X_max = ((double)i + 1) * CELL_WIDTH;
            cell[k].Y_min = j * CELL_HEIGHT;
            cell[k].Y_max = ((double)j + 1) * CELL_HEIGHT;
            cell[k].particleIDs.clear();
            cell[k].maxSigmaV = maxSigmaV;
            k = k + 1;
        }
    }
    for (int i = 0; i < particleCount; i++) {
        // Set random attributes
        double numberxx = 0;
        double numberyy = 0;
        list.push_back(i);

        human[i].age = 38.4 * sqrt(-2 * log(getRandomFloat())) * sin(2 * PI * getRandomFloat());
        human[i].diameter = 2;
        human[i].mass = 0.5 * Mass + Mass;
        human[i].incubationPeriod = 6.7;
        human[i].recoveryPeriod = 21;
        double ve = getRandomFloat();
        human[i].velocity[0] = 0.05787 * sqrt(-1 * log(ve)) * sin(2 * PI * ve);
        human[i].velocity[1] = 0.05787 * sqrt(-1 * log(ve)) * cos(2 * PI * ve);
        human[i].timeInState = 0;
        human[i].score = 0; // Infection score
        human[i].generate = -1; // Infection generation
        human[i].today = 0;
        human[i].viralLoad = 0;
        human[i].immunity = 0;
        human[i].peakViralLoad = 0;
        human[i].isHospitalized = 0;
        human[i].recoveredInHospital = 0;
        human[i].infectionLog_TimeInState.clear();
        human[i].infectionLog_Intervals.clear();
        human[i].infectionLog_TimePoints.clear();
        human[i].nucleicAcidTests.clear();
        human[i].collisionIntervals.clear();
        human[i].collisionTimePoints.clear();
        human[i].isFalsePositive = 0;

        // --- Place particles ---
        // (Original logic for S/E/I/R ratio was commented out, replaced by simple I=1, S=all)
        if (i >= 1) {
            human[i].state = 1; human[i].color = 0x00BFFF; // Susceptible
        }
        else
        {
            human[i].generate = 0;
            human[i].state = 2; human[i].color = 0xFF6666; // Exposed (patient zero)
        }

        if (useRandomLocation == 1) {
        retryRandomLocation:
            human[i].location_x = DOMAIN_MAX_X * getRandomFloat();
            human[i].location_y = DOMAIN_MAX_Y * getRandomFloat();
            numberxx = 0;
            numberyy = 0;
            numberxx = ceil(human[i].location_x / CELL_WIDTH);
            numberyy = ceil(human[i].location_y / CELL_HEIGHT);
            if (numberxx == 0 && numberyy != 0) {
                human[i].cellID = numberxx * CELL_COUNT_Y + numberyy - 1;
            }
            if (numberxx == 0 && numberyy == 0) {
                human[i].cellID = numberxx * CELL_COUNT_Y + numberyy;
            }
            if (numberxx != 0 && numberyy == 0) {
                human[i].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy;
            }
            if (numberxx != 0 && numberyy != 0) {
                human[i].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy - 1;
            }
            if (cell[human[i].cellID].isObstacle == 1) {
                goto retryRandomLocation;
            }
        }
        else { // If not random, place them (but still randomly)
        retryLocation:
            if (human[i].state == 1) {
                human[i].location_x = DOMAIN_MAX_X * getRandomFloat();
                human[i].location_y = DOMAIN_MAX_Y * getRandomFloat();
            }
            if (human[i].state == 2) {
                human[i].location_x = DOMAIN_MAX_X * getRandomFloat();
                human[i].location_y = DOMAIN_MAX_Y * getRandomFloat();
            }
            if (human[i].state == 3) {
                human[i].location_x = DOMAIN_MAX_X * getRandomFloat();
                human[i].location_y = DOMAIN_MAX_Y * getRandomFloat();
            }
            if (human[i].state == 4) {
                human[i].location_x = DOMAIN_MAX_X * getRandomFloat();
                human[i].location_y = DOMAIN_MAX_Y * getRandomFloat();
            }
            numberxx = 0;
            numberyy = 0;
            numberxx = ceil(human[i].location_x / CELL_WIDTH);
            numberyy = ceil(human[i].location_y / CELL_HEIGHT);
            if (numberxx == 0 && numberyy != 0) {
                human[i].cellID = numberxx * CELL_COUNT_Y + numberyy - 1;
            }
            if (numberxx == 0 && numberyy == 0) {
                human[i].cellID = numberxx * CELL_COUNT_Y + numberyy;
            }
            if (numberxx != 0 && numberyy == 0) {
                human[i].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy;
            }
            if (numberxx != 0 && numberyy != 0) {
                human[i].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy - 1;
            }
            if (cell[human[i].cellID].isObstacle == 1) {
                goto retryLocation;
            }
        }
    }
    updateCellIndex();

    // Set environment
    environment.block = 0;
    environment.day = 1;
    environment.month = 1;
    environment.year = 2020;
    // Set virus
    virus.potential = Spotential;
};

// Moves particles and handles boundary/obstacle reflections
void moveParticles() {
    int i = 0;
    double numberx = 0;
    double numbery = 0;
    int k = 1;
    double previousLocation[2] = {};

    for (int i = 0; i < list.size(); i++) {
        if (0 /*getRandomFloat() > 0.05787*/) {
            // (Original logic for stationary particles was empty)
        }
        else {
            previousLocation[0] = human[list[i]].location_x;
            previousLocation[1] = human[list[i]].location_y;
            human[list[i]].location_x = human[list[i]].location_x + human[list[i]].velocity[0] * DT;
            human[list[i]].location_y = human[list[i]].location_y + human[list[i]].velocity[1] * DT;

            // This goto is for handling reflections off obstacles.
            // A particle might bounce into another obstacle, so it re-checks.
        checkReflection:
            int numberxx = 0;
            int numberyy = 0;
            numberxx = ceil(human[list[i]].location_x / CELL_WIDTH);
            numberyy = ceil(human[list[i]].location_y / CELL_HEIGHT);
            if (numberxx == 0 && numberyy != 0) {
                human[list[i]].cellID = numberxx * CELL_COUNT_Y + numberyy - 1;
            }
            if (numberxx == 0 && numberyy == 0) {
                human[list[i]].cellID = numberxx * CELL_COUNT_Y + numberyy;
            }
            if (numberxx != 0 && numberyy == 0) {
                human[list[i]].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy;
            }
            if (numberxx != 0 && numberyy != 0) {
                human[list[i]].cellID = (numberxx - 1) * CELL_COUNT_Y + numberyy - 1;
            }

            // Check for obstacle collision
            if (cell[human[list[i]].cellID].isObstacle == 1) {
                myline1.x1 = human[list[i]].location_x;
                myline1.y1 = human[list[i]].location_y;
                myline1.x2 = previousLocation[0];
                myline1.y2 = previousLocation[1];

                // Top edge
                myline2.x1 = cell[human[list[i]].cellID].X_min;
                myline2.y1 = cell[human[list[i]].cellID].Y_min;
                myline2.x2 = cell[human[list[i]].cellID].X_max;
                myline2.y2 = cell[human[list[i]].cellID].Y_min;

                // Bottom edge
                myline3.x1 = cell[human[list[i]].cellID].X_min;
                myline3.y1 = cell[human[list[i]].cellID].Y_max;
                myline3.x2 = cell[human[list[i]].cellID].X_max;
                myline3.y2 = cell[human[list[i]].cellID].Y_max;

                // Left edge
                myline4.x1 = cell[human[list[i]].cellID].X_min;
                myline4.y1 = cell[human[list[i]].cellID].Y_min;
                myline4.x2 = cell[human[list[i]].cellID].X_min;
                myline4.y2 = cell[human[list[i]].cellID].Y_max;

                // Right edge
                myline5.x1 = cell[human[list[i]].cellID].X_max;
                myline5.y1 = cell[human[list[i]].cellID].Y_min;
                myline5.x2 = cell[human[list[i]].cellID].X_max;
                myline5.y2 = cell[human[list[i]].cellID].Y_max;

                // Reflect velocity and position based on which edge was hit
                if (intersection(myline1, myline2)) { // Top
                    human[list[i]].velocity[1] = -1 * human[list[i]].velocity[1];
                    human[list[i]].location_y = 2 * cell[human[list[i]].cellID].Y_min - human[list[i]].location_y;
                }
                if (intersection(myline1, myline3)) { // Bottom
                    human[list[i]].velocity[1] = -1 * human[list[i]].velocity[1];
                    human[list[i]].location_y = 2 * cell[human[list[i]].cellID].Y_max - human[list[i]].location_y;
                }
                if (intersection(myline1, myline4)) { // Left
                    human[list[i]].velocity[0] = -1 * human[list[i]].velocity[0];
                    human[list[i]].location_x = 2 * cell[human[list[i]].cellID].X_min - human[list[i]].location_x;
                }
                if (intersection(myline1, myline5)) { // Right
                    human[list[i]].velocity[0] = -1 * human[list[i]].velocity[0];
                    human[list[i]].location_x = 2 * cell[human[list[i]].cellID].X_max - human[list[i]].location_x;
                };

                // (This check seems redundant, but preserves original logic)
                if (cell[human[list[i]].cellID].isObstacle == 1) {}
            }

            // Domain boundary reflections
            if (human[list[i]].location_x < 0) {
                human[list[i]].velocity[0] = -1 * human[list[i]].velocity[0];
                human[list[i]].location_x = 0 - human[list[i]].location_x;
            };
            if (ceil(human[list[i]].location_x) > DOMAIN_MAX_X) {
                human[list[i]].velocity[0] = -1 * human[list[i]].velocity[0];
                human[list[i]].location_x = 2 * DOMAIN_MAX_X - human[list[i]].location_x;
            };
            if (human[list[i]].location_y < 0) {
                human[list[i]].velocity[1] = -1 * human[list[i]].velocity[1];
                human[list[i]].location_y = 0 - human[list[i]].location_y;
            };
            if (ceil(human[list[i]].location_y) > DOMAIN_MAX_Y) {
                human[list[i]].velocity[1] = -1 * human[list[i]].velocity[1];
                human[list[i]].location_y = 2 * DOMAIN_MAX_Y - human[list[i]].location_y;
            };
        }
    }
    updateCellIndex(); // Re-index particles after moving
};

double maxRelativeVelocity = 0;
double meanRelativeVelocity = 0;

// Handles particle collisions and disease transmission
void handleCollisions(int step) {
    int numPairsToTest; // Replaces Selectnum
    double potential;
    int l = 0, particleIndexJ, particleIndexK;
    double relativeVelocity[3];
    actualCollisionCount = 0;
    double meanCRSum = 0;
    double meanPotentialSum = 0;

    for (int i = 0; i < MAX_CELLS; i++) {
        // Calculate number of pairs to test (DSMC N-N method)
        numPairsToTest = 0.5 * cell[i].particleCount * cell[i].particleCount * DT / CELL_WIDTH / CELL_HEIGHT * simulationScaleFactor * cell[i].maxSigmaV;
        l = 0;
        while (l < numPairsToTest) {
        retryPairSelection:
            int randomIndexK = floor(getRandomFloat() * cell[i].particleIDs.size());
            int randomIndexJ = floor(getRandomFloat() * cell[i].particleIDs.size());
            if (randomIndexK == cell[i].particleIDs.size() || randomIndexJ == cell[i].particleIDs.size()) {
                goto retryPairSelection;
            }
            particleIndexK = cell[i].particleIDs[randomIndexK];
            particleIndexJ = cell[i].particleIDs[randomIndexJ];

            if (particleIndexK == particleIndexJ || human[particleIndexK].isHospitalized == 1 || human[particleIndexJ].isHospitalized == 1) {
                goto retryPairSelection;
            };

            // Calculate relative velocity
            relativeVelocity[0] = human[particleIndexK].velocity[0] - human[particleIndexJ].velocity[0]; // X
            relativeVelocity[1] = human[particleIndexK].velocity[1] - human[particleIndexJ].velocity[1]; // Y
            relativeVelocity[2] = sqrt(pow(relativeVelocity[0], 2) + pow(relativeVelocity[1], 2)); // Magnitude

            if (maxRelativeVelocity < relativeVelocity[2]) {
                maxRelativeVelocity = relativeVelocity[2];
            }
            // Acceptance-Rejection method
            potential = abs(relativeVelocity[2] * human[particleIndexK].getSigma() / cell[i].maxSigmaV);

            double avgVelocityX = 0.5 * (human[particleIndexK].velocity[0] + human[particleIndexJ].velocity[0]);
            double avgVelocityY = 0.5 * (human[particleIndexK].velocity[1] + human[particleIndexJ].velocity[1]);
            meanCRSum = meanCRSum + relativeVelocity[2];
            meanPotentialSum = meanPotentialSum + potential;

            if (getRandomFloat() < potential) {
                // Collision accepted
                actualCollisionCount = actualCollisionCount + 1;
                double randomnum = getRandomFloat();
                double thetaK = atan2(human[particleIndexK].velocity[1], human[particleIndexK].velocity[0]);
                double thetaJ = atan2(human[particleIndexJ].velocity[1], human[particleIndexJ].velocity[0]);
                double phi = randomnum * 2 * PI;
                double absVelocity[2] = {};
                absVelocity[0] = sqrt(pow(human[particleIndexK].velocity[0], 2) + pow(human[particleIndexK].velocity[1], 2));
                absVelocity[1] = sqrt(pow(human[particleIndexJ].velocity[0], 2) + pow(human[particleIndexJ].velocity[1], 2));

                // Post-collision velocities (elastic collision)
                human[particleIndexK].velocity[0] = absVelocity[1] * cos(thetaJ - phi) * cos(phi) + absVelocity[0] * sin(thetaK - phi) * cos(phi + PI / 2);
                human[particleIndexK].velocity[1] = absVelocity[1] * cos(thetaJ - phi) * sin(phi) + absVelocity[0] * sin(thetaK - phi) * sin(phi + PI / 2);
                human[particleIndexJ].velocity[0] = absVelocity[0] * cos(thetaK - phi) * cos(phi) + absVelocity[1] * sin(thetaJ - phi) * cos(phi + PI / 2);
                human[particleIndexJ].velocity[1] = absVelocity[0] * cos(thetaK - phi) * sin(phi) + absVelocity[1] * sin(thetaJ - phi) * sin(phi + PI / 2);

                // --- Track Collision Stats ---
                if (human[particleIndexK].collisionTimePoints.size() > 1) {
                    double COLL = human[particleIndexK].collisionTimePoints.back() - human[particleIndexK].collisionTimePoints[human[particleIndexK].collisionTimePoints.size() - 2];
                    human[particleIndexK].collisionIntervals.push_back(COLL);
                }
                if (human[particleIndexJ].collisionTimePoints.size() > 1) {
                    double COLL = human[particleIndexJ].collisionTimePoints.back() - human[particleIndexJ].collisionTimePoints[human[particleIndexJ].collisionTimePoints.size() - 2];
                    human[particleIndexJ].collisionIntervals.push_back(COLL);
                }

                // --- Disease Transmission Logic ---
                if (step >= 0) {
                    // S -> E (from I)
                    if (human[particleIndexK].state == 1 && human[particleIndexJ].state == 3) {
                        double vp = calculateInfectionProbability(human[particleIndexJ].viralLoad);
                        if (getRandomFloat() < vp) {
                            human[particleIndexK].state = 2; // Becomes Exposed
                            human[particleIndexK].color = 0xFF6666;
                            human[particleIndexK].timeInState = 0; // Reset time
                            human[particleIndexK].generate = human[particleIndexJ].generate + 1;
                            human[particleIndexK].viralLoad = 0;
                            human[particleIndexJ].score = human[particleIndexJ].score + 1;
                            human[particleIndexJ].infectionLog_TimeInState.push_back(human[particleIndexJ].timeInState);
                            human[particleIndexJ].infectionLog_TimePoints.push_back(human[particleIndexJ].timeInState);
                            human[particleIndexJ].infectionLog_Intervals.push_back(human[particleIndexJ].timeInState);
                        };
                    };
                    if (human[particleIndexK].state == 3 && human[particleIndexJ].state == 1) {
                        double vp = calculateInfectionProbability(human[particleIndexK].viralLoad);
                        if (getRandomFloat() < vp) {
                            human[particleIndexJ].state = 2; // Becomes Exposed
                            human[particleIndexJ].color = 0xFF6666;
                            human[particleIndexJ].timeInState = 0;
                            human[particleIndexJ].generate = human[particleIndexK].generate + 1;
                            human[particleIndexJ].viralLoad = 0;
                            human[particleIndexK].score = human[particleIndexK].score + 1;
                            human[particleIndexK].infectionLog_TimeInState.push_back(human[particleIndexK].timeInState);
                            human[particleIndexK].infectionLog_TimePoints.push_back(human[particleIndexK].timeInState);
                            human[particleIndexK].infectionLog_Intervals.push_back(human[particleIndexK].timeInState);
                        };
                    };
                    // S -> E (from E)
                    if (human[particleIndexK].state == 2 && human[particleIndexJ].state == 1) {
                        double vp = calculateInfectionProbability(human[particleIndexK].viralLoad);
                        if (getRandomFloat() < vp) {
                            human[particleIndexJ].state = 2;
                            human[particleIndexJ].color = 0xFF6666;
                            human[particleIndexJ].timeInState = 0;
                            human[particleIndexJ].generate = human[particleIndexK].generate + 1;
                            human[particleIndexJ].viralLoad = 0;
                            human[particleIndexK].score = human[particleIndexK].score + 1;
                            human[particleIndexK].infectionLog_TimeInState.push_back(human[particleIndexK].timeInState);
                            human[particleIndexK].infectionLog_TimePoints.push_back(human[particleIndexK].timeInState);
                            human[particleIndexK].infectionLog_Intervals.push_back(human[particleIndexK].timeInState);
                        };
                    };
                    if (human[particleIndexK].state == 1 && human[particleIndexJ].state == 2) {
                        double vp = calculateInfectionProbability(human[particleIndexJ].viralLoad);
                        if (getRandomFloat() < vp) {
                            human[particleIndexK].state = 2;
                            human[particleIndexK].color = 0xFF6666;
                            human[particleIndexK].timeInState = 0;
                            human[particleIndexK].generate = human[particleIndexJ].generate + 1;
                            human[particleIndexK].viralLoad = 0;
                            human[particleIndexJ].score = human[particleIndexJ].score + 1;
                            human[particleIndexJ].infectionLog_TimeInState.push_back(human[particleIndexJ].timeInState);
                            human[particleIndexJ].infectionLog_TimePoints.push_back(human[particleIndexJ].timeInState);
                            human[particleIndexJ].infectionLog_Intervals.push_back(human[particleIndexJ].timeInState);
                        };
                    };
                }
            };
            l = l + 1;
        };
        // Update max collision rate for next step
        cell[i].maxSigmaV = maxRelativeVelocity * human[0].diameter;
    }
    meanRelativeVelocity = meanCRSum / numPairsToTest;
    cout << meanRelativeVelocity << endl;
    cout << meanPotentialSum / numPairsToTest << endl;
}

// Simple delay function
void delay(int time) // time*1000 is seconds
{
    clock_t now = clock();
    while (clock() - now < time);
}

// --- Data Output Functions ---

// Outputs infection times for all E/I individuals
void outputInfectionTimes(int step, int number) {
    ofstream outfile;
    char name[10000] = {};
    sprintf_s(name, "G:\\data\\ %dcycle %d net.txt", number, step);
    outfile.open(name);

    for (int i = 0; i < list.size(); i++) {
        if (human[list[i]].state == 3 || human[list[i]].state == 2) {
            outfile << human[list[i]].timeInState << endl;
        }
    }
    outfile.close();
}

// Outputs sorted distributions of Itime and Viral Load
void outputDistributions(int step, int number) {
    ofstream outfile;
    char name[10000] = {};
    vector<double> Itime;
    vector<double> IVL; // Infected Viral Load

    // Output Itime (time in state)
    sprintf_s(name, ".\\data\\ %dcycle %d net.txt", number, step);
    outfile.open(name);
    for (int i = 0; i < list.size(); i++) {
        if (human[list[i]].state == 3 || human[list[i]].state == 2) {
            Itime.push_back(human[list[i]].timeInState);
        }
    }
    sort(Itime.begin(), Itime.end());
    for (int i = 0; i < Itime.size(); i++) {
        outfile << Itime[i] << endl;
    }
    Itime.clear();
    outfile.close();

    // Output Viral Load
    sprintf_s(name, "G:\\data\\ %dcycle %d VL.txt", number, step);
    outfile.open(name);
    for (int i = 0; i < list.size(); i++) {
        if (human[list[i]].state == 3 || human[list[i]].state == 2) {
            IVL.push_back(human[list[i]].viralLoad);
        }
    }
    sort(IVL.begin(), IVL.end());
    for (int i = 0; i < IVL.size(); i++) {
        outfile << IVL[i] << endl;
    }
    IVL.clear();
    outfile.close();
}

// Comparison function for sorting
bool compareDescending(int x, int y) {
    return x > y;
}

vector<int> score;
vector<int> superspreader;
vector<int> gislice;
int generationTracker[MAX_PARTICLES_TOTAL] = {};
clock_t Start, End;

// --- Main Simulation Loop ---

int main(int argc, char** argv) {
    ifstream file("in.txt");
    vector<string> configParameters;
    string str;

    while (file >> str) {
        configParameters.push_back(str);
    }

    for (int currentRun = 0; currentRun <= stoi(configParameters[2]); currentRun++) {
        Start = clock();

        int countS = 0, countI = 0, countE = 0, countR = 0, countD = 0;
        int countH = 0, countHR = 0, countIC = 0, stepSecond = 0;
        int recordCount = 0, recordCountInfectious = 0;
        int isVirusTestDay = 0, testInterval = 0, testResultTime = 0;
        int exposedFalsePositiveCount = 0, infectedFalsePositiveCount = 0;
        int firstThresholdDay = 0;

        double R0_by_generation[9999] = {};
        double sumViralLoad = 0, sumViralLoadSquared = 0;
        double viralLoadPeakTime;

        viralLoadPeakTime = stod(configParameters[0]);
        double immunityDuration = 0.01;
        double testAccuracy = 0; // stod(v[2]);
        double testFalsePositiveRate = 0;
        baseInfectionProbability = stod(configParameters[1]); // 0.0045

        // This logic seems intended to change immunity duration based on run number
        if (currentRun == 31) {
            immunityDuration = 9999999999999999.0;
        }
        else {
            // immunityDuration = (currentRun - 110) * 240 + 1680;
        }
        testResultTime = 0; // Time for test results
        testInterval = 24; // Interval between tests

        initializeConditions();

        ofstream outfile;
        ofstream superfile;
        ofstream GIfile;

        char filename[100];
        sprintf_s(filename, "%d.txt", currentRun);
        outfile.open(filename);
        outfile << "variables =" " \" step \" , \"s\", \"e\", \"i\", \"r\", \"H\", \"HR\",\"D\",\"R0\", \"IO\", \"minIO\",\"TR0\", \"TIO\", \"TminIO\", \"P\", \"EB\", \"IB\", \"Iscore\"" << endl;

        // --- Start of Time Steps ---
        for (int step = 0; step < Nstep; step++) {
            stepSecond = stepSecond + 1;

            cout << "T=" << viralLoadPeakTime << endl;
            cout << "p=" << baseInfectionProbability << endl;
            cout << "LOOP=" << currentRun << "max " << endl;

            // Update date
            if (stepSecond >= 86400) {
                environment.day = environment.day + 1;
                stepSecond = 1;
            }
            if (environment.day == 30) {
                environment.month = environment.month + 1;
                environment.day = 1;
            }
            if (environment.month == 12) {
                environment.year = environment.year + 1;
                environment.month = 1;
            };

            moveParticles();
            handleCollisions(step);
            //outputDistributions(step, currentRun);

            // --- Update Disease State Logic ---
            for (int i = 0; i < list.size(); i++) {
                if (human[list[i]].state == 1) { // Susceptible
                    countS = countS + 1;
                };

                if (human[list[i]].state == 2) { // Exposed
                    // Viral load model (gamma distribution-like)
                    human[list[i]].viralLoad = exp(1) * 0.25 / pow(viralLoadPeakTime, 2) * pow(human[list[i]].timeInState, 2) * exp(-pow(human[list[i]].timeInState, 2) / 4 / pow(viralLoadPeakTime, 2));
                    sumViralLoad = sumViralLoad + human[list[i]].viralLoad;
                    sumViralLoadSquared = sumViralLoadSquared + human[list[i]].viralLoad * human[list[i]].viralLoad;

                    if (human[list[i]].viralLoad >= 0.9) {
                        human[list[i]].state = 3; // Becomes Infectious
                        human[list[i]].color = 0xFF6666; // Red
                    };
                };
                if (human[list[i]].state == 2) { // Exposed (stats)
                    countE = countE + 1;
                    human[list[i]].timeInState = human[list[i]].timeInState + 1;
                    if (human[list[i]].isFalsePositive == 1) {
                        exposedFalsePositiveCount = exposedFalsePositiveCount + 1;
                    }
                };

                if (human[list[i]].state == 3) { // Infectious
                    score.push_back(human[list[i]].score);
                    human[list[i]].viralLoad = exp(1) * 0.25 / pow(viralLoadPeakTime, 2) * pow(human[list[i]].timeInState, 2) * exp(-pow(human[list[i]].timeInState, 2) / 4 / pow(viralLoadPeakTime, 2));

                    // Recovery check
                    if (human[list[i]].viralLoad < 0.001) {
                        if (getRandomFloat() > 0) { // 100% recovery chance
                            human[list[i]].state = 4; // Becomes Recovered
                            human[list[i]].color = 0x00FF00; // Green
                            human[list[i]].timeInState = 0; // Reset time
                            human[list[i]].today = 1;
                            if (human[list[i]].isHospitalized == 1) {
                                human[list[i]].recoveredInHospital = 1;
                            }
                        }
                        else {
                            // (Death logic was commented out)
                        }
                    };
                };
                if (human[list[i]].state == 3) { // Infectious (stats)
                    countI = countI + 1;
                    human[list[i]].timeInState = human[list[i]].timeInState + 1;
                    sumViralLoad = sumViralLoad + human[list[i]].viralLoad;
                    sumViralLoadSquared = sumViralLoadSquared + human[list[i]].viralLoad * human[list[i]].viralLoad;
                    if (human[list[i]].isFalsePositive == 1) {
                        infectedFalsePositiveCount = infectedFalsePositiveCount + 1;
                    }
                }

                if (human[list[i]].state == 4) { // Recovered
                    if (human[list[i]].timeInState >= immunityDuration) {
                        human[list[i]].state = 1; // Back to Susceptible
                    }
                }
                if (human[list[i]].state == 4) { // Recovered (stats)
                    if (human[list[i]].today == 1) {
                        superspreader.push_back(human[list[i]].score);
                    }
                    countR = countR + 1;
                    human[list[i]].isHospitalized = 0;
                    human[list[i]].timeInState = human[list[i]].timeInState + 1;
                    human[list[i]].immunity = 1;
                }
            };

            // --- Testing and Hospitalization Logic ---
            if (countI >= 500000000000000 && firstThresholdDay == 0) { // (This threshold is unreachably high)
                firstThresholdDay = step;
            }
            if (((step - firstThresholdDay) % testInterval) == 1 && step > 1 && firstThresholdDay != 0) {
                isVirusTestDay = 1;
            }
            else {
                isVirusTestDay = 0;
            }

            for (int i = 0; i < list.size(); i++) {
                double T = getRandomFloat();
                double TT = getRandomFloat();

                // Test positive (true positive)
                if (human[list[i]].viralLoad >= 0.001 && human[list[i]].state == 3 && isVirusTestDay == 1 && T <= testAccuracy) {
                    human[list[i]].nucleicAcidTests.push_back(step);
                }

                // Test positive (false positive)
                if (human[list[i]].state == 1 && isVirusTestDay == 1 && TT <= testFalsePositiveRate * (sumViralLoad / (countE + countI))) {
                    human[list[i]].state = 2; // (This is problematic logic, makes S -> E)
                    human[list[i]].timeInState = 0;
                    human[list[i]].isFalsePositive = 1;
                    human[list[i]].generate = 0;
                    human[list[i]].viralLoad = 0;
                }

                // Hospitalization on positive test result
                if (human[list[i]].nucleicAcidTests.empty() == 0) {
                    if ((step - human[list[i]].nucleicAcidTests.back()) == testResultTime) {
                        human[list[i]].isHospitalized = 1;
                    }
                }

                if (human[list[i]].isHospitalized == 1) {
                    countH = countH + 1;
                }
                if (human[list[i]].recoveredInHospital == 1) {
                    countHR = countHR + 1;
                }
            }

            // (Label for 'all dead' scenario)
        jieshu:
            cell[0].particleCount = cell[0].particleCount - countH;
            susceptibleCount = countS;
            exposedCount = countE;
            infectedCount = countI;
            recoveredCount = countR;
            deadCount = countD;
            currentStep = step;

            // --- Calculate R0 and other stats ---
            double R0_recovered = 0;
            double totalScore_recovered = 0;
            double avgInfectionTime = 0;
            double minSymptomTime = 0;

            double R0_currentInfected = 0;
            double totalScore_currentInfected = 0;
            double avgInfectionTime_currentInfected = 0;
            double minInfectionTime_currentInfected = 0;

            double infectedWhoInfectedNone = 0;
            double infectedWhoInfectedOthers = 0;

            char superSpreaderFilename[10000];
            sprintf_s(superSpreaderFilename, "%d %d super.txt", currentRun, step);
            superfile.open(superSpreaderFilename);
            for (int i = 0; i < superspreader.size(); i++) {
                superfile << superspreader[i] << "     " << endl;
            }
            superfile.close();

            char genTimeSliceFilename[10000];
            sprintf_s(genTimeSliceFilename, "%d %d GTslice.txt", currentRun, step);
            GIfile.open(genTimeSliceFilename);
            for (int i = 0; i < list.size(); i++) {
                if (human[list[i]].today == 1) { // Newly recovered today
                    for (int j = 0; j < human[list[i]].infectionLog_Intervals.size(); j++) {
                        GIfile << human[list[i]].infectionLog_Intervals[j] << "     ";
                    }
                    GIfile << endl;
                }
            }
            GIfile.close();

            for (int i = 0; i < list.size(); i++) {
                generationTracker[list[i]] = human[list[i]].generate;
            }
            int maxGeneration = *max_element(generationTracker, generationTracker + list.size());

            for (int i = 0; i < list.size(); i++) {
                // Stats from *newly recovered*
                if (human[list[i]].state == 4 && human[list[i]].today == 1) {
                    totalScore_recovered = totalScore_recovered + human[list[i]].score;
                    if (human[list[i]].score == 0) {
                        avgInfectionTime = avgInfectionTime + 0;
                        minSymptomTime = minSymptomTime + 0;
                    }
                    else {
                        avgInfectionTime = avgInfectionTime + accumulate(human[list[i]].infectionLog_Intervals.begin(), human[list[i]].infectionLog_Intervals.end(), 0.0) / human[list[i]].score;
                        minSymptomTime = minSymptomTime + *min_element(human[list[i]].infectionLog_Intervals.begin(), human[list[i]].infectionLog_Intervals.end());
                    };
                }
                if (human[list[i]].state == 4 && human[list[i]].today == 1) {
                    recordCount = recordCount + 1; // Total newly recovered
                }
                if (human[list[i]].state == 4 && human[list[i]].today == 1 && human[list[i]].score != 0) {
                    recordCountInfectious = recordCountInfectious + 1; // Newly recovered who infected others
                }

                // Stats from *current infected* (not hospitalized)
                if ((human[list[i]].state == 3 || human[list[i]].state == 2) && human[list[i]].isHospitalized == 0) {
                    totalScore_currentInfected = totalScore_currentInfected + human[list[i]].score;
                    if (human[list[i]].score == 0) {
                        avgInfectionTime_currentInfected = avgInfectionTime_currentInfected + 0;
                        minInfectionTime_currentInfected = minInfectionTime_currentInfected + 0;
                        infectedWhoInfectedNone = infectedWhoInfectedNone + 1;
                    }
                    else {
                        avgInfectionTime_currentInfected = avgInfectionTime_currentInfected + accumulate(human[list[i]].infectionLog_Intervals.begin(), human[list[i]].infectionLog_Intervals.end(), 0.0);
                        minInfectionTime_currentInfected = minInfectionTime_currentInfected + *min_element(human[list[i]].infectionLog_Intervals.begin(), human[list[i]].infectionLog_Intervals.end());
                        infectedWhoInfectedOthers = infectedWhoInfectedOthers + 1;
                    };
                }
            }

            // Normalize stats
            R0_recovered = totalScore_recovered / recordCount;
            avgInfectionTime = avgInfectionTime / recordCountInfectious;
            minSymptomTime = minSymptomTime / recordCountInfectious;

            R0_currentInfected = totalScore_currentInfected / (infectedWhoInfectedNone + infectedWhoInfectedOthers);
            avgInfectionTime_currentInfected = avgInfectionTime_currentInfected / totalScore_currentInfected;
            minInfectionTime_currentInfected = minInfectionTime_currentInfected / infectedWhoInfectedOthers;

            if (recordCount == 0) R0_recovered = 0;
            if (recordCountInfectious == 0) { avgInfectionTime = 0; minSymptomTime = 0; }
            if ((infectedWhoInfectedNone + infectedWhoInfectedOthers) == 0) R0_currentInfected = 0;
            if (infectedWhoInfectedOthers == 0) { avgInfectionTime_currentInfected = 0; minInfectionTime_currentInfected = 0; }

            // Reset "today" flag
            for (int i = 0; i < list.size(); i++) {
                if (human[list[i]].state == 4 && human[list[i]].timeInState == 24) {
                    human[list[i]].today = 0;
                    countIC = countIC + 1; // dailyRecoveredCount
                }
            }

            // --- Write step data to file ---
            outfile << step << "    " << countS << "    " << countE << "    " << countI << "    " << countR << "    " << countH << "    " << countHR << "      " << maxGeneration << "    " << R0_recovered << "    " << avgInfectionTime << "    " << minSymptomTime << "    " << R0_currentInfected << "    " << avgInfectionTime_currentInfected << "    " << minInfectionTime_currentInfected << "    " << sumViralLoad << "    " << sumViralLoadSquared << "    " << sqrt(sumViralLoadSquared) << "    " << exposedFalsePositiveCount << "    " << infectedFalsePositiveCount << "   " << countIC << endl;

            if (countI == 0 && countE == 0) {
                break; // End simulation if virus is gone
            }

            cout << step << "  " << cell[0].particleCount << "   " << countS << "    " << countE << "  " << countI << "  " << countR << endl;

            // --- Reset counters for next step ---
            countS = 0;
            countI = 0;
            countE = 0;
            countR = 0;
            countD = 0;
            countH = 0;
            countHR = 0;
            sumViralLoad = 0;
            sumViralLoadSquared = 0;
            countIC = 0;
            recordCount = 0;
            recordCountInfectious = 0;
            exposedFalsePositiveCount = 0;
            infectedFalsePositiveCount = 0;
            score.clear();
            superspreader.clear();

            End = clock();
            cout << "time = " << double(End - Start) / CLOCKS_PER_SEC << "s" << endl;
            cout << "  " << endl;
        };
        // --- End of Simulation Run ---
        outfile.close();

        // --- Post-Simulation Analysis (Generations) ---
        for (int i = 0; i < list.size(); i++) {
            generationTracker[list[i]] = human[list[i]].generate;
        }
        sprintf_s(filename, "%d gennum.txt", currentRun);
        outfile.open(filename);
        int maxGeneration = *max_element(generationTracker, generationTracker + list.size());
        double generationStats[9999][2] = {}; // [0] = total score, [1] = total people

        for (int i = 0; i < list.size(); i++) {
            for (int j = 0; j <= maxGeneration; j++) {
                if (human[list[i]].generate == j) {
                    generationStats[j][0] = generationStats[j][0] + human[list[i]].score;
                    generationStats[j][1] = generationStats[j][1] + 1;
                }
            }
        }

        for (int j = 0; j <= maxGeneration; j++) {
            R0_by_generation[j] = generationStats[j][0] / generationStats[j][1]; // R0 for generation j
            outfile << j << "    " << R0_by_generation[j] << "    " << generationStats[j][0] << "    " << generationStats[j][1] << endl;
        }
        outfile.close();

        // --- Output Generation Time (GT) Data ---
        sprintf_s(filename, "%d GT.txt", currentRun);
        outfile.open(filename);
        for (int i = 0; i < list.size(); i++) {
            if (human[list[i]].infectionLog_Intervals.size() > 0) {
                for (int j = 0; j < human[list[i]].infectionLog_Intervals.size(); j++) {
                    outfile << human[list[i]].infectionLog_Intervals[j] << "     ";
                }
                outfile << endl;
            }
        }
        outfile.close();

        // --- Output Collision Time (CT) Data ---
        sprintf_s(filename, "%d CT.txt", currentRun);
        outfile.open(filename);
        for (int i = 0; i < list.size(); i++) {
            for (int j = 1; j < human[list[i]].collisionIntervals.size(); j++) {
                outfile << human[list[i]].collisionIntervals[j] << "    ";
            }
            outfile << endl;
        }
        outfile.close();
    }
    return 0;
};