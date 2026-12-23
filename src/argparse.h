#ifndef _ARGPARSE_H_
#define _ARGPARSE_H_

#include "utils.h"


class ArgParse
{
public:

    ArgParse(int argc, char** argv);

    std::string help();
    std::string toString();

    void setClonalCluster(const CNAssignCluster& inferred);

    std::string input() const
    {
        return _input;
    }

    std::string inputSEG() const
    {
        return _inputSEG;
    }

    std::string inputBBC() const
    {
        return _inputBBC;
    }

    const std::string& fixedMatrix() const
    {
        return _F;
    }

    const std::string& sampleClonal() const
    {
        return _S;
    }

    int n() const
    {
        return _n;
    }

    int d() const
    {
        return _d;
    }

    int cmax() const
    {
        return _e;
    }

    int j() const
    {
        return _j;
    }

    int nrSeeds() const
    {
        return _p;
    }

    double minprop() const
    {
        return _u;
    }

    double maxHomdelSize() const
    {
        return _maxHomdelSize;
    }

    int m() const
    {
        return _m;
    }

    int s() const
    {
        return _s;
    }

    int maxiter() const
    {
        return _i;
    }

    int rnd() const
    {
        return _r;
    }

    CNAssignCluster cn() const
    {
        return _cn;
    }

    CNAssignCluster scalingCN() const
    {
        return _scalingcn;
    }

    SOLVE_t M() const
    {
        return _M;
    }

    VERBOSITY_t v() const
    {
        return _v;
    }

    const std::string o() const
    {
        return _o;
    }

    double diploidThreshold() const
    {
        return _t;
    }

    int base() const
    {
        return _base;
    }

    double forceAMPDEL() const
    {
        return _f;
    }

    const StringSet& ampdelExempt() const
    {
        return _ampdelExempt;
    }

    const StringSet& cmaxExempt() const
    {
        return _cmaxExempt;
    }

    /// Maximum copy number of the clusters exempt from -e (0 when inferred from fractions)
    int focalmax() const
    {
        return _focalmax;
    }

    const StringSet& cnstatesExempt() const
    {
        return _cnstatesExempt;
    }

    const std::map<std::string, int>& clusterCnstates() const
    {
        return _clusterCnstates;
    }

    CNSTATES_FORMULATION_t cnstatesFormulation() const
    {
        return _cnstatesFormulation;
    }

private:

    /// Number of arguments
    int _argc;
    /// Arguments
    char** _argv;

    /// Input .seg file
    std::string _input;
    /// Input .seg file
    std::string _inputSEG;
    /// Input .seg file
    std::string _inputBBC;
    /// Optional file of fixed A, B, and U entries
    std::string _F;
    /// Optional file of sample-clonal calibration entries
    std::string _S;
    /// Clonal segments
    CNAssignCluster _cn;
    //
    CNAssignCluster _scalingcn;
    /// Help option
    bool _h;
    /// Number of distinct clones
    int _n;
    /// Maximum number of distinct copy-number states
    int _d;
    /// Maximum copy number
    int _e;
    /// Number of parallel threads for Gurobi
    int _j;
    /// Number of seeds
    int _p;
    ///
    double _u;
    /// Maximum cluster-weight fraction that can have a homozygous deletion
    double _maxHomdelSize;
    /// Maximum resident memory
    int _m;
    /// Time limit
    int _s;
    ///
    int _i;
    ///
    int _r;
    ///
    SOLVE_t _M;
    /// Verbosity of the logging
    VERBOSITY_t _v;
    ///
    std::string _o;
    ///
    double _t;
    ///
    int _base;
    bool _baseSpecified;
    ///
    bool _f;
    /// Cluster IDs exempt from the amp-del constraint
    StringSet _ampdelExempt;
    /// Cluster IDs exempt from the maximum copy number -e
    StringSet _cmaxExempt;
    /// Maximum copy number of the clusters exempt from -e (0 when inferred from fractions)
    int _focalmax;
    /// Cluster IDs exempt from the -d limit on distinct tumor copy-number states
    StringSet _cnstatesExempt;
    /// Cluster IDs with their own limit on distinct tumor copy-number states
    std::map<std::string, int> _clusterCnstates;
    /// Formulation of the limit on distinct tumor copy-number states
    CNSTATES_FORMULATION_t _cnstatesFormulation;

    /// Set of total arguments
    std::set<std::string> _args;
    /// Map of boolean to record the presence of required arguments
    std::map<std::string, bool> _required;
    /// Map of boolean to record the present of optional arguments
    std::map<std::string, bool> _optional;

    void parse();
    void parseOptional(const std::string &arg, const std::string &value);
    void parseClonalCopyNumbers(const std::string &value);
    bool checkInt(const std::string &s);
};




#endif // _UTILS_GUROBI_H_
