#include <iostream>
#include <string>

using namespace std;

class Protein {
private:
    string sequence;
    double weight[128];    
    double hydropathy[128]; 

public:
    Protein(string seq) {
        sequence = seq;
        initialize();
    }

    void initialize() {
        for (int i = 0; i < 128; i++) {
            weight[i] = 0.0;
            hydropathy[i] = 0.0;
        }

    
        weight['A'] = 71.08;  weight['R'] = 156.20; weight['N'] = 114.10;
        weight['D'] = 115.09; weight['C'] = 103.14; weight['E'] = 129.12;
        weight['Q'] = 128.13; weight['G'] = 57.05;  weight['H'] = 137.14;
        weight['I'] = 113.16; weight['L'] = 113.16; weight['K'] = 128.17;
        weight['M'] = 131.20; weight['F'] = 147.18; weight['P'] = 97.12;
        weight['S'] = 87.08;  weight['T'] = 101.11; weight['W'] = 186.21;
        weight['Y'] = 163.18; weight['V'] = 99.13;


        hydropathy['A'] =  1.8; hydropathy['R'] = -4.5; hydropathy['N'] = -3.5;
        hydropathy['D'] = -3.5; hydropathy['C'] =  2.5; hydropathy['E'] = -3.5;
        hydropathy['Q'] = -3.5; hydropathy['G'] = -0.4; hydropathy['H'] = -3.2;
        hydropathy['I'] =  4.5; hydropathy['L'] =  3.8; hydropathy['K'] = -3.9;
        hydropathy['M'] =  1.9; hydropathy['F'] =  2.8; hydropathy['P'] = -1.6;
        hydropathy['S'] = -0.8; hydropathy['T'] = -0.7; hydropathy['W'] = -0.9;
        hydropathy['Y'] = -1.3; hydropathy['V'] =  4.2;
    }

public:
    
    double calculateMolWt() {
        double totalWeight = 0.0;
        for (int i = 0; i < sequence.length(); i++) {
            totalWeight += weight [sequence[i]];
        }
        return totalWeight + 18.015; 
    }

    double calculateGRAVY() {
        if (sequence.length() == 0) return 0.0;

        double sumHydro= 0.0;
        for (int i = 0; i < sequence.length(); i++) {
            sumHydro += hydropathy [sequence[i]];
        }

        return sumHydro / sequence.length();
    }


    void showReport() {
        int counts[128] = {0};

        for (int i = 0; i < sequence.length(); i++) {
            char s = sequence[i];
            counts [s]++;
        }

        double gravy = calculateGRAVY();

        cout  << endl;
        cout << "  PROTEIN SEQUENCE ANALYSIS REPORT  " << endl;
        cout << "-------------------------------------" << endl;
        cout << "Sequence       : " << sequence << endl;
        cout << "Length         : " << sequence.length() << " amino acids" << endl;
        cout << "Molecular Wt.  : " << calculateMolWt() << " Daltons" << endl;
        cout << "GRAVY Index    : " << gravy;
        
        if (gravy > 0) {
            cout << " (Hydrophobic / Membrane Protein)" << endl;
        } else {
            cout << " (Hydrophilic / Soluble Protein)" << endl;
        }

        cout  << endl;
        cout << "Amino Acid Frequencies:" << endl;

        char AminoAcid[] = "ACDEFGHIKLMNPQRSTVWY";
        for (int i = 0; i < 20; i++) {
            char aa = AminoAcid[i];
            if (counts [aa] > 0) {
                cout << " - " << aa << " : " << counts [aa] << endl;
            }
        }
        cout << endl;
    }
};

int main() {
    string names[3]{
        "Insulin",
        "Hemoglobin",
        "Glucagon"

    };

    string sequences[3]={
        "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN",
        "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH",
        "MKSIYFVAGLFVMLVQGSWQRSLQDTEEKSRSFSASQADPLSDPDQMNEDKRHSQGTFTSDYSKYLDSRRAQDFVQWLMNTKRNRNNIAKRHDEFERHAEGTFTSDVSSYLEGQAAKEFIAWLVKGRGRRDFPEEVAIVEELGRRHADGSFSDEMNTILDNLAARDFINWLIQTKITDRK"
    };

    for(int i=0; i<3; i++){
        cout << "\n-------------------------" << endl;
        cout << "Protein Name: " << names[i] << endl;
        cout << "--------------------------" << endl;
        
        Protein P(sequences[i]);
        P.showReport();
    }

    return 0;
}