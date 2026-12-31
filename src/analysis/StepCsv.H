#ifndef MTCFD_STEP_CSV_H
#define MTCFD_STEP_CSV_H
#include <fstream>
#include <iomanip>
#include <sstream>
#include <locale>
#include <limits>
#include <string>
#include <vector>

namespace mtcfd
{
using namespace Foam;

// Only the master opens the file. A restart appends a new accounting segment.
class StepCsv
{
    std::ofstream file;
    std::string header, rowHeader;
    std::ostringstream row;
    fileName path;
    long segment = 1;

public:
    explicit StepCsv(const Time& time)
    {
        if (!Pstream::master()) return;
        const fileName dir = time.globalPath()/"postProcessing";
        mkDir(dir);
        path = dir/"MTCFD.csv";
        if (isFile(path))
        {
            std::ifstream in(path.c_str());
            if (!in) FatalErrorInFunction << "Cannot read " << path << exit(FatalError);
            std::getline(in,header);
            std::string line;
            while (std::getline(in,line))
            {
                if (in.eof() || line.find(',') == std::string::npos)
                    FatalErrorInFunction << "Incomplete row in " << path << exit(FatalError);
                segment = std::stol(line.substr(0,line.find(','))) + 1;
            }
            if (in.bad()) FatalErrorInFunction << "Cannot read " << path << exit(FatalError);
        }
        file.open(path.c_str(),std::ios::app);
        if (!file) FatalErrorInFunction << "Cannot open " << path << exit(FatalError);
        row.imbue(std::locale::classic());
        row << std::setprecision(std::numeric_limits<scalar>::max_digits10);
    }

    void begin(const Time& time)
    {
        row.str("");
        rowHeader = "segment,step,time_s,dt_s";
        row << segment << ',' << time.timeIndex() << ',' << time.value()
            << ',' << time.deltaTValue();
    }
    void add(const std::string& name, scalar value, bool valid=true)
    {
        rowHeader += "," + name;
        row << ',';
        if (valid)
        {
            if (!std::isfinite(value))
                FatalErrorInFunction << "Non-finite CSV value for " << name.c_str() << exit(FatalError);
            row << value;
        }
    }
    void ratio(const std::string& name, scalar numerator, scalar denominator)
    {
        add(name, denominator>0 ? numerator/denominator : 0, denominator>0);
    }
    void finish()
    {
        if (header.empty())
        {
            header = rowHeader;
            file << header << '\n';
        }
        if (header!=rowHeader)
            FatalErrorInFunction << "CSV columns changed. Use a fresh case or archive " << path << exit(FatalError);
        file << row.str() << std::endl;
        if (!file) FatalErrorInFunction << "Write failed for " << path << exit(FatalError);
    }
};

// Integrate cell values with actual cell volumes, including graded meshes.
inline scalar integral(const fvMesh& mesh, const volScalarField& field)
{
    long double local = 0;
    forAll(field, celli) local += static_cast<long double>(mesh.V()[celli])*field[celli];
    return returnReduce(scalar(local),sumOp<scalar>());
}

struct SpeciesBudget
{
    scalar initial=0, previous=0, mass=0, raw=0;
    scalar out=0, predicted=0, sumOut=0, sumPredicted=0;
    scalar liquid=0, melted=0, solidified=0;
    void write(StepCsv& csv, const std::string& prefix, scalar dt)
    {
        const scalar change = previous-mass;
        const scalar net = change-out;
        csv.add(prefix+"mass_kg",mass);
        csv.add(prefix+"massLoss_kg",change);
        csv.add(prefix+"massLossCum_kg",initial-mass);
        csv.add(prefix+"netLoss_kg",net);
        csv.add(prefix+"netLossCum_kg",initial-mass-sumOut);
        csv.add(prefix+"netLossRate_kg_s",net/dt);
        csv.add(prefix+"modelEvap_kg",predicted);
        csv.add(prefix+"modelEvapCum_kg",sumPredicted);
        csv.add(prefix+"modelEvapRate_kg_s",predicted/dt);
        csv.add(prefix+"netMinusModel_kg",net-predicted);
        csv.add(prefix+"netMinusModelCum_kg",initial-mass-sumOut-sumPredicted);
        csv.add(prefix+"outflow_kg",out);
        csv.add(prefix+"correctionGain_kg",mass-raw);
        csv.add(prefix+"initialMass_kg",initial);
        csv.add(prefix+"transportResidual_kg",previous-raw-out-predicted);
    }
};

struct Geometry
{
    bool pool=false, keyhole=false, depth=false;
    scalar width=0, length=0, meltDepth=0, keyDepth=0, keyZ=0;
    scalar head=0, tail=0, ratio=0, relative=0;
    scalar minX=0, maxX=0, minZ=0, maxZ=0;
    scalar leftY=0, rightY=0, tailX=0, tailY=0, headX=0, headY=0;
};
}
#endif
