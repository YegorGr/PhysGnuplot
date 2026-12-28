#include "parser.h"

static void AddRow (elp_data_t* data, double t1, double t2, double dt)
{
    assert(data);

    if (data->n_rows >= MAX_ROWS)
        return;

    data->rows[data->n_rows].t1 = t1;
    data->rows[data->n_rows].t2 = t2;
    data->rows[data->n_rows].dt = dt;
    data->n_rows++;
}

// первая пара после таблицы - это dphi_n, вторая - t0
static void AddFooterPair (elp_data_t* data, const char* str, int* footer_pairs)
{
    assert(data);
    assert(str);
    assert(footer_pairs);

    double val = 0.0;
    double err = 0.0;

    if (sscanf(str, " %lf %lf", &val, &err) != 2)
        return;

    if (*footer_pairs == 0)
    {
        data->dphi_n   = val;
        data->dphi_err = err;
    }
    else if (*footer_pairs == 1)
    {
        data->t0     = val;
        data->t0_err = err;
    }

    (*footer_pairs)++;
}

static void AddMark (elp_data_t* data, const char* line)
{
    assert(data);
    assert(line);

    int mark = 0;

    if (sscanf(line, " %d", &mark) == 1 && data->n_marks < MAX_MARKS)
        data->marks[data->n_marks++] = mark;
}

// не зависит от кодировки русских букв в файле
static void ParseLine (elp_data_t* data, const char* line, int* footer_pairs)
{
    assert(data);
    assert(line);

    int    idx = 0;
    double t1  = 0.0;
    double t2  = 0.0;
    double dt  = 0.0;

    if (sscanf(line, " %d , %lf , %lf , %lf", &idx, &t1, &t2, &dt) == 4)
    {
        AddRow(data, t1, t2, dt);
        return;
    }

    if (data->n_rows == 0) return; // шапка до таблицы

    const char* colon = strchr(line, ':');

    if (colon != nullptr)
        AddFooterPair(data, colon + 1, footer_pairs);
    else if (strchr(line, ',') == nullptr)
        AddMark(data, line);
}

err_t ParseElp (const char* filename, elp_data_t* data)
{
    assert(filename);
    assert(data);

    memset(data, 0, sizeof(*data));

    FILE* file = fopen(filename, "r");
    if (file == nullptr)
        return LAB_ERR_FILE;

    char line[MAX_BUFFER] = {};
    int  footer_pairs     = 0;

    while (fgets(line, sizeof(line), file))
        ParseLine(data, line, &footer_pairs);

    fclose(file);

    if (data->n_marks < 2)
    {
        data->marks[0] = 0;
        data->marks[1] = data->n_rows;
        data->n_marks  = 2;
    }

    return (data->n_rows > 5 && footer_pairs >= 2) ? LAB_OK : LAB_ERR_BAD_DATA;
}
