#pragma once

#include <stdlib.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

// Cartella temporanea unica, cancellata alla fine del test (ctest può lanciare i test in parallelo).
struct TempDir {
    std::filesystem::path path;

    TempDir() {
        std::string name = (std::filesystem::temp_directory_path() / "colata_XXXXXX").string();
        if (!mkdtemp(name.data())) throw std::runtime_error("mkdtemp");
        path = name;
    }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;
    ~TempDir() {
        std::error_code ignored;
        std::filesystem::remove_all(path, ignored);
    }

    std::filesystem::path write(const std::string& name, const std::string& text) const {
        std::ofstream(path / name, std::ios::binary) << text;
        return path / name;
    }
    std::string read(const std::string& name) const {
        std::ostringstream s;
        s << std::ifstream(path / name, std::ios::binary).rdbuf();
        return s.str();
    }
};
