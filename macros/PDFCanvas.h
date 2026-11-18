#ifndef APEX_PDFCanvas_h
#define APEX_PDFCanvas_h

#include <TCanvas.h>
// stdlib
#include <string>
#include <memory> 
#include <stdexcept> 
#include <cstdio> 
#include <cstddef> 

class PDFCanvas {
private: 

    std::unique_ptr<TCanvas> canvas{nullptr}; 
    std::string path; 
    std::size_t n_pages{0}; 

public:

    PDFCanvas(std::string _path) : path{_path} {
        
        // check if it has the proper file extension 
        if (path.size() < 4 || (path.substr(path.size()-4) != ".pdf")) {
            throw std::invalid_argument("in <PDFWriter::new_pdf(string)>:"
                " path provided '"+path+"' is invalid, must end with '.pdf'"
            );
        }
        canvas = std::make_unique<TCanvas>(); 
    }    

    ~PDFCanvas() {
        std::printf("in <PDFCanvas(dtor)>: saving pdf '%s', which has %zu pages.\n", path.c_str(), n_pages); 
        canvas->Print(std::string{path+"]"}.c_str());
    }

    /// @return ptr to owned TCanvas
    TCanvas* operator()(void) { return canvas.get(); }

    void write_page() {
        if (n_pages < 1) {
            canvas->Print(std::string{path+"["}.c_str()); 
        } else {
            canvas->Print(std::string{path}.c_str()); 
        }
        ++n_pages; 
    }
};

#endif