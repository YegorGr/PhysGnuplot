#include "elp.h"

const char* ErrToStr (err_t err)
{
    switch (err)
    {
        case LAB_OK:           return "ok";
        case LAB_ERR_FILE:     return "cannot open file";
        case LAB_ERR_BAD_DATA: return "bad data in file";
        case LAB_ERR_NO_MAIN:  return "main experiment file not found";
        case LAB_ERR_SYSTEM:   return "external command failed";
        default:               return "unknown error";
    }
}
