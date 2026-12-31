#include "Tdb.H"
#include <cassert>
#include <fstream>
#include <stdexcept>
#include <iostream>

int main(int argc, char** argv)
{
    assert(argc==2);
    const auto read = [&](const std::string& s)
    {
        std::ofstream(argv[1]) << s;
        mtcfd::Database db({"Al","Cu","Mg","Zn"});
        db.load(argv[1],"LIQUID");
        return db;
    };
    auto db=read(R"(
$ comments, inline terms and multiple intervals
PARAMETER L(SOLID,AL,CU;0) 100 +999; 6000 N !
PARAMETER L(LIQUID,CU,AL;5) 100 +1E-3*T**3-4/T
 +LN(T); 1000 Y 2*T**(-1); 2000 N !
PARAMETER L(LIQUID,ZN,AL,MG;0) 100 7; 2000 N !
PARAMETER L(LIQUID,ZN,CU,AL;0) 100 4; 2000 N !
PARAMETER L(LIQUID,ZN,CU,AL;2) 100 9; 2000 N !
)");
    const auto& f=db.binary[0][1][5];
    assert(std::abs(f.value(100,std::log(100))+1000-0.04+std::log(100))<1e-10);
    assert(f.value(1000,0)==-0.002);
    assert(std::isnan(f.value(2000,0)) && std::isnan(f.value(99,0)));
    assert(db.ternary[0][2][3][0].value(100,0)==7);
    assert(db.ternary[0][1][3][3].value(100,0)==4);
    assert(db.ternary[0][1][3][1].value(100,0)==9);
    for (const char* bad : {"X#; 2000 N !","1; 100 N !","1; 2000 N",
        "1; 2000 N ! PARAMETER L(LIQUID,CU,AL;0) 100 2; 2000 N !",
        "1; 1000 Y 2; 900 N !","1/0; 1000 N !","T*LN(X); 2000 N !"})
    {
        try { read(std::string("PARAMETER L(LIQUID,AL,CU;0) 100 ")+bad); assert(false); }
        catch (const std::runtime_error&) {}
    }
    std::cout << "TDB checks passed\n";
}
