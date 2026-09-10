function jsonContent = readJson(filename)
    jsonContent = jsondecode(fileread(filename));
end