#include "Tdb.H"
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <map>
#include <stdexcept>

namespace mtcfd {
namespace {
std::string upper(std::string s)
{
    for (char& c : s) c = std::toupper(static_cast<unsigned char>(c));
    return s;
}

// Restricted expressions: signed sums of products of constants, T and LN(T).
struct Reader
{
    std::string text;
    size_t pos = 0;
    explicit Reader(const std::string& s) : text(upper(s)) {}
    char peek()
    {
        pos = text.find_first_not_of(" \r\t\n", pos);
        return pos == std::string::npos ? 0 : text[pos];
    }
    bool eat(char c)
    {
        if (peek() != c) return false;
        ++pos;
        return true;
    }
    void require(bool ok, const std::string& message)
    {
        if (!ok) throw std::runtime_error(message + " near " +
            (pos < text.size() ? text.substr(pos,40) : "<end>"));
    }
    void need(char c) { require(eat(c), std::string("Expected ") + c); }
    std::string word()
    {
        peek();
        const size_t start = pos;
        while (pos < text.size() && (std::isalnum(static_cast<unsigned char>(text[pos])) || text[pos]=='_')) ++pos;
        require(pos != start, "Expected identifier");
        return text.substr(start,pos-start);
    }
    double number()
    {
        require(peek()!=0, "Expected number");
        char* end = nullptr;
        const char* first = text.c_str()+pos;
        const double x = std::strtod(first,&end);
        require(end!=first && std::isfinite(x), "Expected finite number");
        pos += end-first;
        return x;
    }
    double exponent()
    {
        if (peek()!='*' || text.compare(pos,2,"**")!=0) return 1;
        pos += 2;
        bool bracket = eat('(');
        double n = number();
        if (bracket) need(')');
        return n;
    }
    std::vector<Term> expression()
    {
        std::vector<Term> terms;
        do
        {
            double sign = 1;
            if (eat('-')) sign = -1;
            else eat('+');
            Term term{sign,0,0};
            bool divide = false;
            for (;;)
            {
                const double factor = divide ? -1 : 1;
                if (eat('T')) term.p += factor*exponent();
                else if (peek()=='L')
                {
                    require(word()=="LN","Only LN(T) is supported");
                    need('('); need('T'); need(')');
                    term.q += factor*exponent();
                }
                else
                {
                    const double x = number();
                    require(!divide || x!=0, "Division by zero");
                    term.c *= divide ? 1/x : x;
                }
                divide = eat('/');
                if (!divide && !eat('*')) break;
            }
            require(std::isfinite(term.c) && std::isfinite(term.p) && std::isfinite(term.q)
                && term.q>=0 && term.q==std::floor(term.q),"Invalid coefficient or exponent");
            terms.push_back(term);
        } while (peek()=='+' || peek()=='-');
        need(';');
        return terms;
    }
    Function function()
    {
        Function f;
        f.name = text.substr(0,pos);
        double low = number();
        for (;;)
        {
            auto terms = expression();
            double high = number();
            require(low>=0 && high>low, "Invalid temperature interval");
            f.ranges.push_back({low,high,std::move(terms)});
            const auto flag = word();
            if (flag=="N") break;
            require(flag=="Y","Expected Y or N");
            low = high;
        }
        if (peek()) word(); // optional reference identifier
        require(!peek(),"Unexpected trailing text");
        return f;
    }
};
}

Database::Database(const std::vector<std::string>& names)
:
    elements(names), binary(names.size()), ternary(names.size())
{
    const size_t n = names.size();
    for (size_t i=0; i<n; ++i)
    {
        elements[i] = upper(names[i]);
        binary[i].resize(n);
        ternary[i].resize(n);
        for (size_t j=i+1; j<n; ++j)
        {
            binary[i][j].resize(4); // L0 through L3, extended on demand
            if (j+1<n) ternary[i][j].resize(n);
        }
    }
}

void Database::load(const std::string& path, const std::string& phase)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open "+path);
    std::map<std::vector<int>,std::map<int,Function>> groups;
    std::string line, pending;
    int lineNo=0, count=0;
    try
    {
        while (std::getline(file,line))
        {
            ++lineNo;
            pending += line.substr(0,line.find('$')) + " ";
            size_t end;
            while ((end=pending.find('!'))!=std::string::npos)
            {
                Reader r(pending.substr(0,end));
                pending.erase(0,end+1);
                const auto command = r.word();
                if (command=="ELEMENT" || command=="PHASE" || command=="CONSTITUENT"
                 || command=="TYPE_DEFINITION" || command=="FUNCTION") continue;
                r.require(command=="PARAMETER","Expected PARAMETER L");
                const auto kind = r.word();
                r.need('(');
                if (r.word()!=upper(phase)) continue;
                r.require(kind=="L","Only L is supported in the selected phase");
                std::vector<int> ids;
                while (r.eat(','))
                {
                    const auto element = r.word();
                    const auto it = std::find(elements.begin(),elements.end(),element);
                    r.require(it!=elements.end(),"Unknown element "+element);
                    ids.push_back(int(it-elements.begin()));
                }
                r.require(ids.size()==2 || ids.size()==3,"Expected two or three elements");
                r.need(';');
                const double degree = r.number();
                r.require(degree>=0 && degree==std::floor(degree)
                    && degree<=(ids.size()==2 ? 1024 : 2),"Invalid interaction order");
                r.need(')');
                auto key = ids;
                std::sort(key.begin(),key.end());
                r.require(std::adjacent_find(key.begin(),key.end())==key.end(),"Repeated element");
                auto f = r.function();
                if (ids.size()==2)
                {
                    auto& pair = binary[key[0]][key[1]];
                    const size_t n = size_t(degree);
                    if (n>=pair.size()) pair.resize(n+1);
                    r.require(pair[n].ranges.empty(),"Duplicate binary L");
                    if (ids[0]>ids[1] && n%2)
                        for (auto& interval : f.ranges)
                            for (auto& term : interval.terms) term.c = -term.c;
                    pair[n] = std::move(f);
                }
                else
                {
                    auto& group = groups[key];
                    // Map each input slot to its actual element before sorting.
                    int slot = 1+int(std::find(key.begin(),key.end(),ids[int(degree)])-key.begin());
                    r.require(!group.count(slot),"Duplicate ternary L");
                    f.zeroOrder = degree==0;
                    group[slot] = std::move(f);
                }
                ++count;
            }
        }
        if (file.bad() || pending.find_first_not_of(" \t\r\n")!=std::string::npos)
            throw std::runtime_error("Read failure or missing !");
        if (!count) throw std::runtime_error("No L parameters for "+phase);
        for (auto& item : groups)
        {
            const auto& key = item.first;
            auto& dest = ternary[key[0]][key[1]][key[2]];
            for (auto& entry : item.second)
            {
                bool common = item.second.size()==1 && entry.second.zeroOrder;
                dest[common ? 0 : entry.first] = std::move(entry.second);
            }
        }
    }
    catch (const std::exception& e)
    {
        throw std::runtime_error(path+":"+std::to_string(lineNo)+" "+e.what());
    }
}
}
