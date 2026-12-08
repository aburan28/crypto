// This file is a part of RCKangaroo software
// (c) 2024, RetiredCoder (RC)
// License: GPLv3, see "LICENSE.TXT" file
// https://github.com/RetiredC


#include "utils.h"
#include <wchar.h>

#ifdef _WIN32

#else

void _BitScanReverse64(u32* index, u64 msk) 
{
    *index = 63 - __builtin_clzll(msk); 
}

void _BitScanForward64(u32* index, u64 msk) 
{
    *index = __builtin_ffsll(msk) - 1; 
}

u64 _umul128(u64 m1, u64 m2, u64* hi) 
{ 
    uint128_t ab = (uint128_t)m1 * m2; *hi = (u64)(ab >> 64); return (u64)ab; 
}

// Portable equivalents of x86 SHRD/SHLD, including masked shift counts.
u64 __shiftright128(u64 low, u64 high, u8 shift)
{
    return (u64)((((uint128_t)high << 64) | low) >> (shift & 63));
}

u64 __shiftleft128(u64 low, u64 high, u8 shift)
{
    return (u64)(((((uint128_t)high << 64) | low) << (shift & 63)) >> 64);
}

u64 GetTickCount64()
{
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC_RAW, &ts);
	return (u64)(ts.tv_nsec / 1000000) + ((u64)ts.tv_sec * 1000ull);
}
#endif

/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#define DB_REC_LEN			32
#define DB_FIND_LEN			9
#define DB_MIN_GROW_CNT		2

//we need advanced memory management to reduce memory fragmentation
//everything will be stable up to about 8TB RAM

#define MEM_PAGE_SIZE		(128 * 1024)
#define RECS_IN_PAGE		(MEM_PAGE_SIZE / DB_REC_LEN)
#define MAX_PAGES_CNT		(0xFFFFFFFF / RECS_IN_PAGE)

MemPool::MemPool()
{
	pnt = 0;
}

MemPool::~MemPool()
{
	Clear();
}

void MemPool::Clear()
{
	int cnt = (int)pages.size();
	for (int i = 0; i < cnt; i++)
		free(pages[i]);
	pages.clear();
	pnt = 0;
}

void* MemPool::AllocRec(u32* cmp_ptr)
{
	void* mem;
	if (pages.empty() || (pnt + DB_REC_LEN > MEM_PAGE_SIZE))
	{
		if (pages.size() >= MAX_PAGES_CNT)
			return NULL; //overflow
		pages.push_back(malloc(MEM_PAGE_SIZE));
		pnt = 0;
	}
	u32 page_ind = (u32)pages.size() - 1;
	mem = (u8*)pages[page_ind] + pnt;
	*cmp_ptr = (page_ind * RECS_IN_PAGE) | (pnt / DB_REC_LEN);
	pnt += DB_REC_LEN;
	return mem;
}

void* MemPool::GetRecPtr(u32 cmp_ptr)
{
	u32 page_ind = cmp_ptr / RECS_IN_PAGE;
	u32 rec_ind = cmp_ptr % RECS_IN_PAGE;
	return (u8*)pages[page_ind] + DB_REC_LEN * rec_ind;
}

TFastBase::TFastBase()
{
	memset(lists, 0, sizeof(lists));
	memset(Header, 0, sizeof(Header));
}

TFastBase::~TFastBase()
{
	Clear();
}

void TFastBase::Clear()
{
    // Only populated buckets own allocations. Preserve Header and the on-disk format.
    for (u32 index : occupied_buckets)
    {
        TListRec& list = lists[index >> 16][(index >> 8) & 255][index & 255];
        free(list.data);
        list.data = NULL;
        list.capacity = 0;
        list.cnt = 0;
    }
    occupied_buckets.clear();
    record_count = 0;
    for (int i = 0; i < 256; ++i)
        mps[i].Clear();
}

u64 TFastBase::GetBlockCnt()
{
    return record_count;
}

// http://en.cppreference.com/w/cpp/algorithm/lower_bound
int TFastBase::lower_bound(TListRec* list, int mps_ind, u8* data)
{
	int count = list->cnt;
	int it, first, step;
	first = 0;
	while (count > 0)
	{
		it = first;
		step = count / 2;   
		it += step;
		void* ptr = mps[mps_ind].GetRecPtr(list->data[it]);
		if (memcmp(ptr, data, DB_FIND_LEN) < 0)
		{
			first = ++it;
			count -= step + 1;
		}
		else
			count = step;
	}
	return first;
}
 
u8* TFastBase::AddDataBlock(u8* data, int pos)
{
	TListRec* list = &lists[data[0]][data[1]][data[2]];
	if (list->cnt >= list->capacity)
	{
		u32 grow = list->capacity / 2;
		if (grow < DB_MIN_GROW_CNT)
			grow = DB_MIN_GROW_CNT;
		u32 newcap = list->capacity + grow;
		if (newcap > 0xFFFF)
			newcap = 0xFFFF;
		if (newcap <= list->capacity)
			return NULL; //failed
		list->data = (u32*)realloc(list->data, newcap * sizeof(u32));
		list->capacity = newcap;
	}
	int first = (pos < 0) ? lower_bound(list, data[0], data + 3) : pos;
	memmove(list->data + first + 1, list->data + first, (list->cnt - first) * sizeof(u32));
	u32 cmp_ptr;
	void* ptr = mps[data[0]].AllocRec(&cmp_ptr);
	list->data[first] = cmp_ptr;
	memcpy(ptr, data + 3, DB_REC_LEN);
	if (list->cnt == 0)
        occupied_buckets.push_back(((u32)data[0] << 16) | ((u32)data[1] << 8) | data[2]);
    list->cnt++;
    ++record_count;
	return (u8*)ptr;
}

u8* TFastBase::FindDataBlock(u8* data)
{
	bool res = false;
	TListRec* list = &lists[data[0]][data[1]][data[2]];
	int first = lower_bound(list, data[0], data + 3);
	if (first == list->cnt)
		return NULL;
	void* ptr = mps[data[0]].GetRecPtr(list->data[first]);
	if (memcmp(ptr, data + 3, DB_FIND_LEN))
		return NULL;
	return (u8*)ptr;
}

u8* TFastBase::FindOrAddDataBlock(u8* data)
{
	void* ptr;
	TListRec* list = &lists[data[0]][data[1]][data[2]];
	int first = lower_bound(list, data[0], data + 3);
	if (first == list->cnt)
		goto label_not_found;
	ptr = mps[data[0]].GetRecPtr(list->data[first]);
	if (memcmp(ptr, data + 3, DB_FIND_LEN))
		goto label_not_found;
	return (u8*)ptr;
label_not_found:
	AddDataBlock(data, first);
	return NULL;
}

//slow but I hope you are not going to create huge DB with this proof-of-concept software
bool TFastBase::LoadFromFile(char* fn)
{
    Clear();
    FILE* fp = fopen(fn, "rb");
    if (!fp)
        return false;
    auto fail = [&]() { fclose(fp); Clear(); return false; };
    if (fread(Header, 1, sizeof(Header), fp) != sizeof(Header))
        return fail();
    for (u32 i = 0; i < 256; ++i)
        for (u32 j = 0; j < 256; ++j)
            for (u32 k = 0; k < 256; ++k)
            {
                u16 count;
                if (fread(&count, 1, sizeof(count), fp) != sizeof(count))
                    return fail();
                if (!count)
                    continue;
                TListRec& list = lists[i][j][k];
                u32 capacity = count + (count / 2 < DB_MIN_GROW_CNT ? DB_MIN_GROW_CNT : count / 2);
                if (capacity > 0xFFFF)
                    capacity = 0xFFFF;
                list.data = (u32*)malloc(capacity * sizeof(u32));
                if (!list.data)
                    return fail();
                list.capacity = (u16)capacity;
                occupied_buckets.push_back((i << 16) | (j << 8) | k);
                for (u32 m = 0; m < count; ++m)
                {
                    u32 compressed;
                    void* ptr = mps[i].AllocRec(&compressed);
                    if (!ptr || fread(ptr, 1, DB_REC_LEN, fp) != DB_REC_LEN)
                        return fail();
                    list.data[m] = compressed;
                    ++list.cnt;
                    ++record_count;
                }
            }
    fclose(fp);
    return true;
}

bool TFastBase::SaveToFile(char* fn)
{
	FILE* fp = fopen(fn, "wb");
	if (!fp)
		return false;
	if (fwrite(Header, 1, sizeof(Header), fp) != sizeof(Header))
	{
		fclose(fp);
		return false;
	}
	for (int i = 0; i < 256; i++)
		for (int j = 0; j < 256; j++)
			for (int k = 0; k < 256; k++)
			{
				TListRec* list = &lists[i][j][k];
				fwrite(&list->cnt, 1, 2, fp);
				for (int m = 0; m < list->cnt; m++)
				{
					void* ptr = mps[i].GetRecPtr(list->data[m]);
					if (fwrite(ptr, 1, DB_REC_LEN, fp) != DB_REC_LEN)
					{
						fclose(fp);
						return false;
					}
				}
			}
	fclose(fp);
	return true;
}

bool IsFileExist(char* fn)
{
	FILE* fp = fopen(fn, "rb");
	if (!fp)
		return false;
	fclose(fp);
	return true;
}

int GetExeDir(char* out_dir, int out_dir_size)
{
	if (!out_dir || out_dir_size == 0) return 0;
	out_dir[0] = '\0';

#ifdef _WIN32
	DWORD len = GetModuleFileNameA(NULL, out_dir, (DWORD)out_dir_size);
	if (len == 0) return 0;

	// If the buffer is too small, Windows returns out_dir_size (truncated) for GetModuleFileNameA.
	if ((int)len >= out_dir_size) {
		out_dir[0] = '\0';
		return 0;
	}

	// Cut off exe name, leave directory
	char* last_slash = strrchr(out_dir, '\\');
	if (last_slash) *last_slash = '\0';
	return 1;

#else
	// /proc/self/exe is a symlink to the running executable on Linux
	ssize_t len = readlink("/proc/self/exe", out_dir, out_dir_size - 1);
	if (len < 0) return 0;

	// readlink does NOT null-terminate
	out_dir[len] = '\0';

	// Cut off exe name, leave directory
	char* last_slash = strrchr(out_dir, '/');
	if (last_slash) *last_slash = '\0';
	return 1;
#endif
}
